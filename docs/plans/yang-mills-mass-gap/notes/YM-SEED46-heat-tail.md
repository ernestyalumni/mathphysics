# YM-SEED46. A signed heat integral with a paid upper cutoff

## Result

In the SEED44–45 test the integral over the middle heat time may end at a finite U. The signed contribution above U, including its allocated negative term, is at most
\[
  \boxed{E_U=\frac{C_g^4 m^2 e^{-24U}}{192\lambda\omega}
       \min\{N,\ 290+207360\,I(X;Z)\},\qquad C_g=14^3\,8^4 .}       \tag{1}
\]
Here \(U\ge2\), m counts middle links, N counts pairs of endpoint chord positions, \(\lambda=2/25\) and \(\omega\) is a reserved fraction of the quadratic subtraction. Since \(N=O(m^2)\) and \(I(X;Z)=O(m)\), at fixed \(\omega\) and error one can take \(U=(\log m)/8+O(1)\). This bound is uniform for \(\beta\ge1\).

The finite range retains the signs of the directional gradients. Section 2 gives a sufficient condition. Section 3 proves the information factor using a fourth-degree potential for the array of conditional mean scores. The two filtrations need not commute.

## Labels

**Conjectured** pending independent review. **Source-claims** for the geometry and endpoint test. The PI supplied the exact heat derivative. Two author-side readers checked the time-dependent comparison and the potential. One supplied the positive deletion argument of §4 and one supplied the parity control. Paper only.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in SEED4-first-mask SEED6-signed SEED44-reveals SEED45-separator SEED45b-heat-separator
do
    git show ecbba20ea:"$N/YM-$f.md" | grep -n '^###'
done
~~~

### 1. The common heat posterior

Use the unselected pure SU(2) Wilson law on sides \(4s,8s,8s,8s\), \(s\ge8,\ \beta\ge1\). Take \(X=S_0,\ Z=S_{\lfloor s/4\rfloor},\ Y=S_s\) of SEED45. The reading \(T_u\) applies independent round heat of time u with generator \(\Delta/2\) to all m links of Z. Keep the SEED44 prefixes \(H,K\), next squares W,V, and
\(\Sigma=\sum_{j,k}E_{H,K}\) under the true joint prefix laws. There are \(N=N_XN_Y\) position pairs.

At fixed H,K write p for the density of \(T_u\), and a,b for the two separate densities of W,V given \(T_u=z,H,K\). Use probability Haar. All three depend on u. Put
\[
             R_u(w,v)=\int p(z)a(w,z)b(v,z)\,dz .
\]
This is the product mixture of SEED45 (1). At time zero \(R_0=\mathsf P\) is the actual pair by separation. At infinity \(R_\infty=\mathsf Q\) is the product of the two marginals given H,K. We use densities and laws interchangeably in integrals.

Both p and \(pa\) solve heat, and likewise \(pb\). Thus
\(\partial_u a=\Delta a/2+\nabla\log p\cdot\nabla a\). Differentiating the product and integrating by parts in z gives
\[
                -\dot R_u=\int p\,\nabla a\cdot\nabla b\,dz .        \tag{2}
\]
The two drifts integrate to \(-\int p\Delta(ab)\). Together with the other three Laplacians this leaves the negative mixed gradient in \(\dot R_u\). At the fixed regulator the conditional densities are positive and smooth on compact groups. The limit follows from convergence of heat to Haar. There is just one heat reading for both predictors.

### 2. Spend the quadratic subtraction along heat time

Use \(L,Z_2\) of SEED44b (1). They are fixed functions of \(H,K,w,v\) throughout, with \(L^2\le(229/100)Z_2,\ 0\le Z_2\le25/4\). Write
\[
 B(u)=\Sigma R_u Z_2,\quad B_\infty=\Sigma\mathsf Q Z_2,\quad
 S_\theta(u)=-\Sigma\dot R_u(L-\lambda\theta Z_2),\quad
 \Gamma(u)=\Sigma\int\frac{\dot R_u^2}{R_u}\,dw\,dv .
\]
For an absolutely continuous decreasing \(\theta(u)\in[0,1]\) tending to zero, put
\[
   D(u)=\Sigma(R_u-\mathsf Q)L-\lambda[\theta(u)B(u)+B_\infty].
\]
Then for \(0\le\tau<U\),
\[
 \begin{split}
 D(\tau)&=-\lambda B_\infty+
    \int_\tau^\infty [S_{\theta(u)}(u)-\lambda|\theta'(u)|B(u)]\,du,\\
 [S_{\theta(u)}(u)]^2&\le3 B(u)\Gamma(u).                           \tag{3}
 \end{split}
\]
Differentiate D and use its limit. The second line follows by Cauchy–Schwarz since \((\sqrt{229/100}+\lambda\cdot5/2)^2<3\). Convergence follows from §§3–4.

With \(\tau=0,\theta(0)=1\) we have \(D(0)=\mathcal T\) of SEED44 (8), so take \(e_\tau=0\). Alternatively use \(\theta(\tau)=1/2\) and \(e_\tau=42(135/2)m\beta^2\tau^2\). Then \(\mathcal T\le D(\tau)+e_\tau\) by SEED45 (4) and SEED45b (1). Take \(0<\omega<\theta(\tau)\), a linear decrease to \(\omega\) on \([\tau,U]\), and \(\theta(u)=\omega e^{-12(u-U)}\) above U.

With \(E_U\) as in (1), set
\[
 J_{\tau,U}=\int_\tau^U
                [S_{\theta(u)}(u)-\lambda|\theta'(u)|B(u)]\,du .
\]
A sufficient first-mask test is
\[
 \boxed{\frac{283}{220}\Delta_n+
  \frac{64}{55}\big[e_\tau-\lambda B_\infty+J_{\tau,U}+E_U\big]
           \le p_n(2\epsilon-\epsilon^2),\qquad\epsilon=1/150000 .} \tag{4}
\]
Here \(p_n=(1-1/n)^n\) and \(\Delta_n\) is the clipping price of SEED42b. This is SEED44 (10) with its additional nonnegative rebate dropped. The finite-range term can keep signs across time and positions. A weaker estimate replaces it by
\[
         \int_\tau^U
      \frac{[S_{\theta(u)}(u)_+]^2}{4\lambda|\theta'(u)|B(u)}\,du . \tag{5}
\]
Use zero when \(B(u)=0\) by (3). Otherwise the scalar square inequality gives the bound pointwise. The same argument bounds the high-time price by the integral of \(3\Gamma(u)/(4\lambda|\theta'(u)|)\) from U onwards.

### 3. Conditional mean scores across both reveals

At fixed u and \(T_u=z\) use the vector
\[
         V_*=\nabla_z\log p(T_u=z\mid X,Y)-v(z)
\]
with any common subtraction in the same frame. The density here conditions on the **full ends**. Let \(\alpha\) be the increment of its conditional mean in passing from \(H,K,z\) to \(H,W,K,z\), and \(\gamma\) the analogous increment for \(H,K,V,z\). Differentiating the conditional integrals gives \(\alpha=\nabla\log a,\ \gamma=\nabla\log b\), since the common subtraction cancels. Conditional Jensen in (2) under the probability on z proportional to \(pab\) gives
\[
 \Gamma(u)\le\Sigma E_{z|H,K}
   \int a(w,z)b(v,z)(\alpha\cdot\gamma)^2\,dw\,dv
   \le\Sigma E_{z|H,K} E_a|\alpha|^2\,E_b|\gamma|^2 .               \tag{6}
\]
The product in the middle expression is at fixed \(z,H,K\). The outer histories have their original joint distribution. One may first integrate over z and then average histories conditional on z.

We prove an array estimate for the last expression for **any** vector \(V_*\) bounded in norm by \(D_*>0\). Normalize by \(D_*\) and fix \(z,H,K\). Use P for the conditional joint law of W,V at these pins and Q for the product of its two marginals. Let f be the conditional mean of the normalized vector after seeing W,V. Write
\[
 x=E_P f,\quad l=E_P[f|W]-x,\quad r=E_P[f|V]-x,\quad
 h=f-x-l-r,\qquad d=|l|^2|r|^2 .
\]
The normalized product of variances in (6) is \(Qd\). Define
\[
 \Phi(x)=|x|^2+|x|^4/144,\qquad
 D_\Phi=P[\Phi(f)-\Phi(x+l)-\Phi(x+r)+\Phi(x)] .
\]
We claim
\[
                D_\Phi\ge (Qd)/288-720\,D_{\rm KL}(P\Vert Q).       \tag{7}
\]
At \(y=x+l+r\) use \(\Phi(f)\ge\Phi(y)+\nabla\Phi(y)\cdot h+|h|^2\).
The mixed gradient difference
\[
 R=\nabla\Phi(y)-\nabla\Phi(x+l)-\nabla\Phi(x+r)+\nabla\Phi(x)
\]
is the third derivative applied to \(l,r\) at \(x+(l+r)/2\), since that derivative is affine. This midpoint averages two unit-ball predictors. Hence \(|R|\le |l||r|/6\) and \(R\cdot h+|h|^2\ge-d/144\). For the remaining gradient terms use \(E[h|W]=-E[r|W]\) and \(E[h|V]=-E[l|V]\). Expanding the polynomial gives
\[
 D_\Phi\ge P\left[
   -\Phi''(x)[l,r]+\frac{2d+4(l\cdot r)^2}{144}-\frac{d}{144}
                         \right]\ge P J,\qquad
 J=d/144-\Phi''(x)[l,r].
\]
The cubic terms cancel against the gradients at \(x+l,x+r\). Under Q the bilinear term averages to zero. Since \(d\le16,\ \|\Phi''(x)\|\le25/12\), we have \(|J|\le(19/9)\sqrt d<9\). Taylor's bound gives
\[
 Q\exp(-J/720)\le1-\frac{Qd}{144\cdot720}
                   +\frac{(5/2)Qd}{720^2}=1-\frac{Qd}{288\cdot720}
\]
using \(e^{9/720}(19/9)^2/2<5/2\). Jensen with the density change to P proves (7).

The mixed differences telescope in the true law given z. Their sum in expectation is at most \(145/144\), since the single-axis subtractions each dominate the initial corner by Jensen, and the terminal potential is at most \(145/144\). The sum of the local relative entropies averaged over z is \(I(X;Y\mid T_u)\) by SEED45 (3). Consequently
\[
 \begin{split}
 \Sigma E_{z|H,K} E_a|\alpha|^2 E_b|\gamma|^2
 &\le D_*^4\min\{N,\ 290+207360 I(X;Y\mid T_u)\}\\
 &\le D_*^4\min\{N,\ 290+207360 I(X;Z)\}.                          \tag{8}
 \end{split}
\]
The alternative N is the unit-ball variance estimate for each term. The last line uses \(X\perp Y\mid Z,T_u\) and \(I(X;Z\mid T_u)=I(X;Z)-I(X;T_u)\). Also \(I(X;Z)\le21N_X\) by SEED6 (12) and data processing from the first intervening skin. No commutation of conditional projections is used.

### 4. Uniform gauge cancellation at high heat

Take u at least two. For the one-link heat kernel k, SEED4 §4 gives
\[
                |k-1|,\ \|\nabla k\|\le b_1=8e^{-3u/2}<1/2.
\]
The conditional law of raw Z at fixed X,Y is invariant under independent site gauges on its vertices, since those vertices are disjoint from the two ends. Thus the heated conditional density is a mixture of orbit densities. For fixed input links on the middle graph an orbit density integrates a product of heat factors over independent Haar site gauges. Each factor has the form
\[
            k(z_e^{-1}g_x Z_e g_y^{-1})
\]
for an edge \(e=(x,y)\) and observation \(z_e\). The graph is simple of degree at most eight and has no triangles by the lattice geometry.

Delete e from this integral. For every remaining edge expand \(k=(1-b_1)+(k-1+b_1)\) into two nonnegative terms and call the second active. In the normalized deletion law conditional on the gauges the activity indicators are independent, each with probability at most \(p_1=2b_1/(1+b_1)\). Given the active graph, if the component at x is a tree disjoint from y, its root gauge is independent Haar. Indeed each active edge averages to \(b_1\) over a leaf. In this case the integral of the derivative of the deleted factor is zero by Haar normalization.

Otherwise the active component at x contains a three-edge nonbacktracking walk from x. A path to y has length at least three after deletion, and a path to a cycle can be continued along the cycle. There are at most \(7^3\) such walks, each with three distinct edges. Their total probability is at most \((7p_1)^3\). Restoring the deleted factor costs at most \(1/(1-b_1)\) in the log derivative. Hence
\[
 \|\nabla_{z_e}\log p(T_u=z\mid X,Y)\|
   \le \frac{b_1(7p_1)^3}{1-b_1}
   \le C_g e^{-6u}.
\]
The last bound uses \((1-b_1)(1+b_1)^3\ge1\), and mixtures inherit the bound by averaging the log gradients with their posterior weights. This proof allows arbitrary actual endpoint values. It does not allow pins fixing any of the middle frames.

Use \(v=0,\ D_*=C_g\sqrt m e^{-6u}\) in (6)–(8). On the last time interval \(|\theta'|=12\omega e^{-12(u-U)}\). Integrating \(3\Gamma/(4\lambda|\theta'|)\) now gives (1).

### 5. Two limits of the estimate

For an abstract example let X and Y be the same list of n independent fair signs. Reveal X from the left and Y from the right. Use the parity of the list for the bounded vector in (8), with no extra observation. At each of the n position pairs on the anti-diagonal the two prefixes together lack just one bit. Either next reading reveals the parity, so both conditional variances equal one there. No constant bound for arbitrary such vectors independent of information is possible. This is a probability control on (8), not a Wilson lower bound.

For the actual Wilson problem take \(U\ge2\) large enough for (1) to be at most \(10^{-7}\). For example it suffices to impose
\[
  24U\ge\log\frac{10^7 C_g^4 m^2 (290+207360\cdot21N_X)}
                         {192\lambda\omega}.
\]
At \(\tau=0\), with \(\Delta_n\le10^{-6}\), the remaining sufficient condition \(J_{0,U}-\lambda B_\infty\le10^{-6}\) then implies (4) since \(p_n\ge1/4\). A small total entropy per unit area does not imply this bound.

## Not done / not checked

**GAP:** The signed integral from the paid starting time to U is uncontrolled at the required absolute size. The heat time is auxiliary. The upper cutoff grows with the number of links even at fixed physical separation. The family uses \(s=\lceil L_{\rm phys}/a_{\rm mesh}\rceil\), cutoff at the issued outer index first and then the same outer returns. No other mask, physical seed or continuum gap follows from the large-time estimate.

## Resume here

Subtract the flat orbit log gradient as the common vector in (6). A moment bound for the residual over the actual Wilson field, followed by a paid truncation in (8), can improve the dependence on the coupling without a uniform curvature assumption on all the pins.
