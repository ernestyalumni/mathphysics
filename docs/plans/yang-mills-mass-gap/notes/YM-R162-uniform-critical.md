# YM-R162 | An absolute cost and its signed slope on growing very cold tori

## Result

Consider the actual periodic fundamental \(SU(2)\) Wilson integral with coordinate sizes \(b\le N_i\le2b\), integers \(b\ge2\), \(W=\prod N_i\) sites and bare parameter \(t\). Use probability Haar, unit quaternions, the shifted action \(S=\sum_p(1-\operatorname{Re}U_p)\) over elementary faces once, and the normalization
\[
 I_N=\int e^{-tS},\quad j(t)=\int e^{-t(1-\operatorname{Re}g)}\,dg,\qquad
 Z_N=I_N/j(t)^{3W}.
\]
Write \(D_N\) for the scalar periodic Laplacian determinant with the constant mode omitted. There are real numbers \(\gamma_N\), bounded by an absolute constant, such that uniformly for **\(t\ge b^{48}\)** and \(t\) sufficiently large, with \(\epsilon=1/128\),
\[
 \begin{aligned}
 Z_N(t)&=\frac{W^{3/2}t^{3/2}}{2^{9/2}\sqrt\pi\,D_N^3}
                  \left(\log t+\gamma_N+O(t^{-\epsilon})\right),\\
 t\mathbb E_N S&=\frac{9(W-1)}2+3-\frac1{\log t+\gamma_N}
                                            +O(t^{-\epsilon}).       \tag{1}
 \end{aligned}
\]
The expectation is against the ordinary Wilson probability. For the strip \(B=(b,2b,2b,2b)\) and cube \(C=(2b,2b,2b,2b)\) set \(K_b=2\log Z_B-\log Z_C\). The normalizing powers of \(j\) cancel since \(W_C=2W_B\). In this range
\[
 \begin{aligned}
 K_b(t)&=\tfrac32\log t+\log\log t+
       \log(2^{9/2}/\sqrt\pi)-3\log\Phi_b(2b)+O(1/\log t),\\
 tK_b'(t)&=\tfrac32+\frac1{\log t}+O((\log t)^{-2}).                 \tag{2}
 \end{aligned}
\]
The product \(\Phi_b(2b)\) is defined below. The slope uses an insertion in the integral. We never differentiate an asymptotic remainder. This is an absolute cancellation between growing boxes, on the very cold side where the cost is **large**. The hypothesis excludes the physical logarithmic trajectory.

## Labels

**conjectured** in the program ledger. Paper calculation. The fixed-box leading coefficient, the constant-link idea, the rank-one angular calculation and the aspect product are from YM-R83d, *Absolute critical prefactor for the periodic SU(2) Wilson transfer*. Here we need uniform errors with a growing dimension, the next constant in the bracket and a signed action estimate. No numerical estimates, simulation or kernel replay are used.

## Evidence

Constants below are independent of \(N,b,t\). Dimensions are real unless we complexify a linear map to compute determinants. A link has one quaternion for each positive direction at each site, also at extent two. Distances in the group are geodesic, comparable with quaternion chord distances. All products of tangent spaces use sum-of-squares norms.

### 1. Four handles and a partition by signs

Let \(H_i\) be the straight coordinate loops based at zero. Choose a smooth class function \(0\le\chi\le1\) with \(\chi(h)+\chi(-h)=1\) supported where the angle from one is less than \(0.53\pi\). For example take a smooth symmetric transition in the real part, constant on the two caps. Multiplying every wrapping link in any one direction by \(-1\) changes the sign of just that handle and preserves the full action. Both \(I_N\) and its action insertion therefore equal **sixteen times** the respective integral weighted by \(\prod_i\chi(H_i)\). The weights remove any overlap ambiguity between sign choices.

Use the following chart, writing imaginary quaternions as vectors.
\[
 U_{x,i}=g_x\exp(v_{x,i})\exp(a_i)g_{x+i}^{-1},
 \qquad g_0=1,\qquad |N_i a_i|<0.55\pi.                             \tag{3}
\]
Addition of sites is periodic. The four constant vectors \(a_i\) have the metric \(\sqrt W\,|da|\). The field \(v\) has zero sum in each direction and is orthogonal to ordinary vertex gradients. Its dimension is \(q=9(W-1)\). Pinning only \(g_0\) leaves common color orientations in \(a\). In intermediate Jacobians we take the volume element for \(\sqrt W\,a\), putting back \(W^6\) when using \(da\). The ordinary group metric gives Haar density \(h_0=(2\pi^2)^{-1}\) per variable relative to metric volume.

### 2. The derivative and quadratic form at commuting constants

Write \(A_i=\exp a_i\). At \(v=0\) trivialize gauge tangents with \(g_x\exp \xi_x\) and link outputs by removing their two endpoint gauges and multiplying on the right by \(A_i^{-1}\). The derivative sends
\[
  (\xi,da,dv)\mapsto
    \xi_x-\operatorname{Ad}(A_i)\xi_{x+i}+L_i\,da_i+dv_{x,i},         \tag{4}
\]
where \(L_i\) is the right-translated differential of the exponential with determinant \(\operatorname{sinc}^2|a_i|\), \(\operatorname{sinc}r=\sin r/r\). This determinant follows from the polar density of the unit three-sphere.

First let all \(a_i\) be collinear, \(a_i=\alpha_i n\) for a unit \(n\). In an adjoint color basis the weights are \(\sigma=0,1,-1\). At an ordinary nonzero Fourier index \(k\) write
\[
 z_i=1-e^{2\pi{\rm i} k_i/N_i},\qquad
 w_i=1-e^{{\rm i}(2\pi k_i/N_i+2\sigma\alpha_i)},\qquad
 \lambda=|w|^2,\quad p=|z^*w|/|z|.
\]
The nonzero-mode gauge line is \(w\), while the allowed \(v\)'s form \(z^\perp\). There is uniform transversality,
\[
       p\ge c|z|\ge c'/b,\qquad |w|\le C|z|.                        \tag{5}
\]
Indeed for \(1\le k_i\le N_i-1\), the real part of \(\bar z_i w_i\) is
\(4\sin(\pi k_i/N_i)\sin(\pi k_i/N_i+\sigma\alpha_i)\cos(\sigma\alpha_i)\).
The shifted argument has distance from either endpoint of \([0,\pi]\) at least \(0.45\) times the original distance. Writing \(r,r'\) for the two nearest-end distances, \(\sin r'\ge\sin(0.45r)\ge0.45\sin r\) by monotonicity and concavity on \([0,\pi/2]\). This and \(\cos(0.55\pi/2)>1/2\) give at least \((9/40)|z_i|^2\). Zero components of \(z\) contribute zero to this inner product. The upper estimate follows from \(|w-z|\le C/b\).

For a flat background the linearized face curl of a link variation \(u\) at this mode has components \(w_j u_i-w_i u_j\), up to signs and isometries. This follows by differentiating the four factors in a plaquette, with the two constant transports commuting. Since the price is half the squared quaternion distance to one, the Hessian on \(v\) is the compression of \(\lambda I-ww^*\) to \(z^\perp\). Its eigenvalues are \(\lambda,\lambda,p^2\), so it is bounded below by \(cb^{-2}I\). The nonzero-mode Jacobian in (4) is \(p\). The quotient by the square root of this Hessian determinant is therefore exactly \(\lambda^{-1}\) per mode and color. These products use all ordinary nonzero indices and all three weights once. Complexification preserves real determinants and singular values with multiplicities, including self-opposite indices.

Projecting the pinned vertex variables \(\xi\) onto mean-zero \(\eta\) contributes \(W^{-3/2}\). In each color the Gram matrix of the map from the \(W-1\) free entries is \(I-\mathbf1\mathbf1^{\mathsf T}/W\) with determinant \(1/W\). The omitted mean is \(-\eta_0\) and its contribution in (4) lies in the constant-link component, giving a triangular block with the \(L_i\). Write \(J(a,v)\) for the absolute chart Jacobian in the scaled metric, and \(Q_a\) for the \(v\)-Hessian at \(a,0\). At the commuting constants,
\[
 \frac{J(a,0)}{\sqrt{\det Q_a}}
  =W^{-3/2}\prod_i\operatorname{sinc}^2|a_i|\,
                D_N^{-3}\left(\frac{D_N(\theta)}{D_N}\right)^{-2},
 \quad \theta_i=2N_i\alpha_i,                                      \tag{6}
\]
where
\[
 D_N(\theta)=\prod_{k\ne0}\lambda_\theta(k),\qquad
 \lambda_\theta(k)=4\sum_i\sin^2((2\pi k_i+\theta_i)/(2N_i)).
\]
Even for a nonzero twist we omit the **ordinary zero index**. Independent changes of signs of the \(\theta_i\) preserve the product by changing summation indices.

The inverse norm of (4) is at most \(Cb^3\) here. On nonzero modes first recover the mean-zero vertex part by projection on \(z\), costing \(Cb\) by (5). Recover \(dv\) by subtraction, pin the vertex field at a cost at most \(1+\sqrt W\), and invert the four constant blocks of bounded inverse after subtracting the known gauge contribution. The forward norm is bounded. In pointwise exponential coordinates for input and output group variables the first derivative has a uniform Lipschitz bound near these base points in the scaled product metrics. Indeed the link formulas have bounded second derivatives on fixed small charts, involve only the incident variables, and a variation of the common \(a\) repeated over all sites has exactly the chosen scaled norm. Cauchy and bounded vertex degree then bound the product-space bilinear norm. The same local argument bounds the operator-norm change of \(S_{vv}\) by \(C(|a-\bar a|+\|v\|_2)\) from any nearby \((\bar a,0)\), using the unscaled difference of the constants and bounded third derivatives of a single face.

### 3. Controlling the shifted determinant without a volume loss

Uniformly for \(|\theta_i|\le1.1\pi\),
\[
 \left|\partial_{\theta_i}\log D_N(\theta)\right|\le C|\theta_i|,
 \qquad \left|\log(D_N(\theta)/D_N)\right|\le C|\theta|^2 .           \tag{7}
\]
Fix \(i\), let \(n=N_i\), \(u=\theta_i\), and keep the other twists fixed. At transverse index \(k'\) let \(\cosh\omega=1+\frac12\sum_{j\ne i}4\sin^2((2\pi k_j+\theta_j)/(2N_j))\). The complete product in direction \(i\) is \(2(\cosh(n\omega)-\cos u)\), by factoring the polynomial with roots \(e^{{\rm i}(2\pi k_i+u)/n}\). For \(k'\ne0\), with centered representatives \(r_j\) for the transverse indices, \(n\omega\ge c|r'|\). In fact the angular distances of \(2\pi k_j+\theta_j\) to \(2\pi N_j\mathbb Z\) are at least \(0.9\pi|r_j|\) for nonzero \(r_j\), and \(\operatorname{arsinh}(x)\ge c x\) on \([0,\sqrt3]\). The absolute log derivative is at most \(|u|/(\cosh(c|r'|)-1)\), summable over nonzero integer triples.

At \(k'=0\) omit \(k_i=0\), even if \(\omega>0\). The remaining log sum is even in \(u\). With \(d=\cosh\omega,\ a=(2\pi k_i+u)/n\), a summand's second derivative is
\((d\cos a-1)/(n^2(d-\cos a)^2)\).
Its absolute value is at most \(1/(n^2(d-\cos a))\le C/\min(k_i,n-k_i)^2\). Sum and integrate from zero. This proves the first bound in (7), and integration one coordinate at a time proves the second.

### 4. Uniform coverage and injectivity where needed

Set \(L=(\log t)/t\), \(s=A W L\) for a large absolute \(A\). The region \(S>s\) contributes at most \(e^{-ts}\) to the raw integral, or \(C W(1+t)e^{-ts}\) with the centered insertion \(tS-q/2-3\). Both are negligible, for example compared with
\[
 B_N(t)=h_0^{3W+1}W^{3/2}(2\pi/t)^{q/2}D_N^{-3}t^{-3}.
\]
Indeed \(D_N\le16^{W-1}\) and \(B_N(t)\ge\exp(-C W\log t)\). We will also use this observation with any fixed positive multiple of \(s\), increasing \(A\) in advance.

Every configuration with \(S\le s\) in the support of the sign weight is near a based gauge transform of a commuting constant field. To quantify this, choose paths from zero which first take all the steps in direction one, then two, then three, then four, without wrapping. Prefixes agree, so their union is a spanning tree. Write \(g_x\) temporarily for the tree transport to \(x\) and transform links by \(g_x U_{x,i}g_{x+i}^{-1}\). This sends tree links to one. In tree gauge, a link differs from one, or from \(H_i\) for a wrapping link, by at most \(Cb^2\sqrt S\). For an ordinary link sort the path with that link appended, requiring only \(O(b)\) swaps of the final step. For a wrapping link reorder the appended path to put a full \(i\)-run first and then the tree path to the head. Both words have the same step counts on the lift, and at most \(Cb^2\) neighboring swaps suffice. Each costs at most \(C\sqrt S\). Also, interchanging the two whole coordinate runs in the based \(ij\) plane uses its \(N_i N_j\) distinct faces once each. Cauchy gives
\[
      |H_i H_j-H_j H_i|\le C b\sqrt S.
\]
The difference is twice the imaginary-vector cross product. Four vectors with pairwise cross products at most \(d\) can be made collinear with errors at most \(C\sqrt d\), preserving lengths. If the largest length is below \(\sqrt d\), any common axis will do. Otherwise project onto the largest vector's axis, keeping length and the closer sign. This moves each vector by at most twice its perpendicular component. Retain the real parts of \(H_i\). We get commuting handles \(\bar H_i\), still in the angle caps, moved by at most \(C b^{1/2}S^{1/4}\).

There are \(O(b^3)\) wrapping links. Thus the total product-metric distance to the flat tree-gauge representative with these handles is at most
\[
 C(b^4\sqrt S+b^2 S^{1/4})\le C_A(b^6 L^{1/2}+b^3 L^{1/4})=o(b^{-6}).
                                                                        \tag{8}
\]
For the last step \(b\le t^{1/48}\). The flat representative is based gauge equivalent to (3) with \(\bar a_i=N_i^{-1}\log\bar H_i,\ v=0\), by the commuting coordinate transports. Undo the tree gauge.

At this reference point, the derivative bounds in section 2 give local inverse radius \(c b^{-3}\) in parameters and covered radius \(c' b^{-6}\) in the image. Indeed subtract the linear part, compose with its inverse and iterate the resulting contraction on the parameter ball of radius \(c b^{-3}\). The derivative of the correction has norm at most \(Cb^3 c b^{-3}<1/2\). These are local metric charts with uniformly bounded coordinate constants. The angular buffer between \(0.53\pi\) and \(0.55\pi\) accommodates these variations. The resulting parameter displacement is at most \(Cb^3\) times (8), hence \(o(b^{-3})\). Throughout that neighborhood \(S_{vv}\ge c b^{-2}I\) by (5) and the Lipschitz estimate. In the entire section \(v=0\), even for noncommuting \(a\), the first variation along \(v\) vanishes. By translation invariance its link derivative is constant in each direction, while \(v\) has zero sum there. In particular, writing \(S_0=S(a,0)\), we have
\[
 S\ge S_0+c b^{-2}\|v\|^2,\qquad
          \|v\|\le C b\sqrt s\le C_A b^3 L^{1/2}.                    \tag{9}
\]

We make precise where the chart is one-to-one. Use a domain with the angle bounds in (3), \(S_0\le 2s\), and \(\|v\|\le C_* b\sqrt s\), with a sufficiently large fixed \(C_*\). This contains the preimages just found. On this domain
\[
 S_0=2W\sum_{i<j}|\operatorname{Im}A_i\times\operatorname{Im}A_j|^2,
 \quad\text{so there are collinear }\tilde a_i
 \text{ with }|\tilde a_i|=|a_i|,\quad |a-\tilde a|\le C_A L^{1/4}.   \tag{10}
\]
The same largest-vector argument works on the imaginary parts, and \(|a_i|\le0.55\pi/2\) makes the inverse sine on this range Lipschitz. Consequently the derivative at \(a,0\) has inverse norm at most \(Cb^3\) by perturbation of (4) at \(\tilde a,0\). The scaled displacement is \(O(\sqrt W L^{1/4})=o(b^{-3})\). Likewise (9)'s first inequality holds throughout this domain.

Suppose two representations in this domain have identical links. Write \(R=C_* b\sqrt s\). The four based transports differ from the corresponding \(\exp(N_i a_i)\) by at most \(C\sqrt b R\), by Cauchy along the axes. Logarithms are uniformly Lipschitz on the closed \(0.55\pi\) cap, so \(|a-a'|\le C b^{-1/2}R\). Comparing transports from zero to each site on paths of length \(O(b)\) then gives \(d(g_x,g_x')\le C\sqrt b R\), since the start is pinned. The scaled parameter distance is at most \(Cb^{5/2}R=o(b^{-3})\). Both preimages thus fall in the injectivity ball at the first \(g,a,0\), by the derivative bounds and the same local inverse argument. This proves injectivity within the one weighted sign chart. Claims of injectivity across the sixteen unweighted charts would be incorrect.

### 5. Integrate the transverse modes including a centered insertion

Compare at each \(a\) with the commuting \(\tilde a\) of (10), making a measurable choice by ordered ties. Let \(Q=Q_{\tilde a}\) and \(S_*=S_0+v^{\mathsf T}Qv/2\). Throughout the domain above, with constants allowed to depend on the fixed \(A,C_*\),
\[
 \begin{split}
  S-S_* &= O((L^{1/4}+b^3 L^{1/2})\|v\|^2),\\
  |\log J(a,v)-\log J(\tilde a,0)|
           &\le C b^7(L^{1/4}+b^3 L^{1/2}).                          \tag{11}
 \end{split}
\]
The first bound uses the exact stationarity and the Hessian comparison. For the second use the trivializations in (4) at the two points. Use the scaled product metrics of (3) for operator norms and put \(\delta=|a-\tilde a|+\max_e|v_e|\) with unscaled coordinate differences. The operator-norm change of the chart derivative is \(O(\delta)\) by the local link formula, and \(Cb^3\delta<1/2\) in this range for all sufficiently large \(t\). In particular each gauge column changes by \(O(\max_i|a_i-\tilde a_i|+\max_e|v_e|)\) with bounded row and column incidence. Repeating the four constant variations with the \(\sqrt W\) scaling gives the same operator bound on those columns. Multiplying by the inverse bound \(Cb^3\) and the dimension \(O(b^4)\) bounds the log determinant change, since a relative matrix perturbation of norm \(d<1/2\) changes all singular values of the relative map by at most \(d\). The sign weight differs **additively** from \(\prod_i\chi(\exp N_i a_i)\) by \(O(\sqrt b\,\|v\|)\).

Here are details of the error accounting. In particular (11) and \(Q\ge cb^{-2}I\) give \(S=S_0+(\tfrac12+o(1))v^{\mathsf T}Qv\) uniformly on the domain. The domain \(S_*\le c_0 s\) under the angle bounds is contained in our parameter domain and in \(S\le s\) for a sufficiently small absolute \(c_0\), by the lower bound on \(Q\) and (11). Conversely, on our domain \(S\le s\) implies \(S_*\le 2s\), since \(|S-S_*|\le o(1) v^{\mathsf T}Qv\). For \(S_*\le2s\) with \(C_*\) chosen large enough,
\[
 t|S-S_*|\le C b^6(\log t)(L^{1/4}+b^3L^{1/2}).
\]
The changes to exponential, Jacobian and sign weight together are bounded in the integrand by \(C b^7L^{1/4}\log t\) times the unweighted comparison density \(e^{-tS_*}J(\tilde a,0)\). For the integral with insertion \(tS-q/2-3\) replace it by \(tS_*-q/2-3\), at total error at most
\[
           C b^{11} L^{1/4}(\log t)^2
                \ \le\ C t^{-1/48}(\log t)^{9/4}                     \tag{12}
\]
times that same density. This includes the factor \(O(W\log t)\) bounding the insertion on the comparison region. In particular controlling just a relative \(o(1)\) error in the partition would not justify the action calculation.

The comparison integrals can be extended to all \(v\) and the full angular box in (3), using the commuting choice by lengths for every \(a\). For \(S_*>c_0s\) use half the exponent for a bound \(e^{-c_0ts/2}\). Integrating the remaining Gaussian with a possible factor \(1+q+tS_*\) costs at most \(C^W(1+W)\) times the scale of the unweighted Gaussian at \(t\), by using a further fixed fraction of the exponent for the linear factor. Equations (6) and (7) bound the remaining determinant ratio. This makes the tail negligible relative to \(B_N(t)\) by the choice of \(A\). This argument also bounds the difference between the two cutoff sets. The actual \(S>s\) tail was discarded before any chart change.

Write \(y_i=W^{1/4}\operatorname{Im}A_i\) and
\(f(y)=\sum_{i<j}|y_i\times y_j|^2\). Now \(S_0=2f(y)\). The change of variables in the constant block gives
\[
 \prod_i \operatorname{sinc}^2|a_i|\,da
       =W^{-3}\prod_i(1-|y_i|^2/\sqrt W)^{-1/2}\,dy.
\]
Define on this angular box, and set equal to zero outside,
\[
 A_N(y)=
 \left(\frac{D_N(\theta)}{D_N}\right)^{-2}
 \prod_i \frac{\chi(\exp(N_i a_i))}
                {\sqrt{1-|y_i|^2/\sqrt W}},
 \qquad \theta_i=2N_i|a_i|.                                        \tag{13}
\]
The signs can be dropped by the reflection of Fourier indices. The class function depends only on \(|a_i|\). These amplitudes equal one at zero, are supported in a fixed ball and are uniformly bounded and Lipschitz. This follows from (7), the support buffer, bounded \(N_i/W^{1/4}\) and the angular range in (3).

Integrating the gauges contributes \(h_0^{-(W-1)}\) against the metric volume, and probability Haar on the links contributes \(h_0^{4W}\). Together with (6), \(W^6\) for the constant columns and the last change of variables the common factor is
\[
                P_N=16 h_0^{3W+1} W^{3/2}
                           (2\pi/t)^{q/2}D_N^{-3}.
\]
The Gaussian average of \(t v^{\mathsf T}Qv/2\) is exactly \(q/2\). We obtain
\[
 \begin{aligned}
 I_N/P_N &= \int e^{-2tf(y)}A_N(y)\,dy + O(t^{-3-\epsilon}),\\
 I_N\big(t\mathbb E_N S-q/2-3\big)/P_N
         &= \int (2tf(y)-3)e^{-2tf(y)}A_N(y)\,dy+O(t^{-3-\epsilon}).
                                                                        \tag{14}
 \end{aligned}
\]
For the errors use (12) and the unweighted angular-box integral \(O(t^{-3}\log t)\) proved next. The displayed errors are after division by \(P_N\), including the factor sixteen. For clarity the following quantities have to tend to zero.

| Step | Sufficient bound up to absolute factors |
|---|---|
| Coverage distance in (8) divided by the image radius | \(b^{12}L^{1/2}+b^9L^{1/4}\) |
| Scaled collinear displacement in (10) divided by the parameter radius | \(b^5 L^{1/4}\) |
| Injectivity distance divided by the parameter radius | \(b^{17/2}L^{1/2}\) |
| Relative quadratic perturbation in (9) and (11) | \(b^2(L^{1/4}+b^3 L^{1/2})\) |
| Log Jacobian change in (11) | \(b^7(L^{1/4}+b^3 L^{1/2})\) |
| Insertion error in (12), after angular integration and removal of \(t^{-3}\) | \(b^{11}L^{1/4}(\log t)^3\) |

The last requirement costs the largest power against \(t^{1/4}\). At \(b\le t^{1/48}\) it gives \(t^{-1/48}(\log t)^{13/4}=O(t^{-1/128})\). We keep slack in both exponents.

### 6. The critical integral to the next term

Put \(x=(2t)^{-1/2}\), \(y=r\Omega\) with \(\Omega\in S^{11}\) regarded as a \(3\times4\) matrix. On the sphere the zeros of \(f\) are the rank-one matrices
\(\mathcal M=\{n u^{\mathsf T}:n\in S^2,\ u\in S^3\}\).
This parametrization is isometric locally for the product metric and two-to-one, so the induced volume is \(4\pi^3\). The polynomial \(f\) is the sum of squared two-row two-column minors. In coordinates with \(n,u\) first coordinate vectors its quadratic part normal to \(\mathcal M\) on the sphere is the Euclidean squared norm of the remaining \(2\times3\) submatrix. For a global check write \(\sigma_1\ge\sigma_2\ge\sigma_3\) for the singular values. On the unit sphere a rank-zero matrix is impossible and the closest unit rank-one matrix has squared Frobenius distance \(2(1-\sigma_1)\), by maximizing \(n^{\mathsf T}\Omega u\). The sum of squared minors equals \(\sum_{i<j}\sigma_i^2\sigma_j^2\) by orthogonal invariance of the exterior-square norm. Thus \(f\ge\sigma_1^2(1-\sigma_1^2)\ge\operatorname{dist}(\Omega,\mathcal M)^2/6\) since \(\sigma_1^2\ge1/3\). The six-dimensional normal bundle has a fixed smooth tubular neighborhood. In its normal coordinate \(z\) the phase is \(|z|^2+O(|z|^3)\), with Jacobian \(1+O(|z|)\), uniformly along the compact submanifold.

For any Lipschitz function \(B\) on the sphere and \(0<\eta\le1\), write \(\|B\|_*=\|B\|_\infty+\operatorname{Lip}(B)\). Then
\[
 \begin{aligned}
 \int_{S^{11}}\! e^{-f/\eta^2}B\,d\Omega
     &=\pi^3\eta^6\int_{\mathcal M}B\,dV+O(\eta^7\|B\|_*),\\
 \int_{S^{11}}\!(f/\eta^2-3)e^{-f/\eta^2}B\,d\Omega
     &=O(\eta^7\|B\|_*).                                             \tag{15}
 \end{aligned}
\]
In the tube substitute \(z=\eta z'\). Both exponentials have a common Gaussian upper bound. The difference of their arguments is bounded by \(C\eta |z'|^3\), and the Jacobian and test function errors cost \(C\eta |z'|\|B\|_*\). For the second line the same bounds hold with a fixed polynomial factor in \(|z'|\), and the leading Gaussian integral vanishes since the mean of \(|z'|^2\) is three. Outside the tube the error is exponentially small. These arguments use only fixed dimension.

First take amplitude \(\mathbf1_{r\le1}\). With \(r=\sqrt x\,u\), the first integral in (14) becomes
\[
 x^6\int_0^{1/\sqrt x}u^{11}\int_{S^{11}}e^{-u^4f(\Omega)}\,d\Omega\,du
     =x^6\left(2\pi^6\log(1/x)+c_*+O(x)\right).
\]
Indeed for \(u\ge1\) the radial integrand is \(4\pi^6/u+O(u^{-3})\) by (15), defining the finite constant \(c_*\) by integration after subtracting that leading term on \(u\ge1\). The second integral is exactly
\[
  -\tfrac14\int_{S^{11}} e^{-f(\Omega)/x^2}\,d\Omega
                     =-\pi^6 x^6+O(x^7).
\]
This follows by radial differentiation of \(r^{12}e^{-r^4 f(\Omega)/x^2}\), including the lower endpoint.

For the remaining amplitude let
\(B_r(\Omega)=A_N(r\Omega)-\mathbf1_{r\le1}\).
It vanishes for \(r>R_0\) with fixed \(R_0\) and has \(\|B_r\|_*\le Cr\) up to that radius. Below \(\sqrt x\) both integrals cost \(O(x^{13/2})\). Above it apply (15) at \(\eta=x/r^2\). The total angular error is at most
\(Cx^7\int_{\sqrt x}^{R_0}r^{-2}\,dr=O(x^{13/2})\).
The extra leading term of the first integral is
\[
           \pi^3 x^6\int_0^{R_0}\!\!\int_{\mathcal M}
                         B_r\,dV\,\frac{dr}{r}
\]
up to the same error for extending to zero. There is no extra leading term of the second. This also proves the unweighted bound used in (14), by integrating over a fixed larger ball. Define
\[
      \gamma_N=\log 2+c_*/\pi^6+
                \pi^{-3}\int_0^{R_0}\!\!\int_{\mathcal M}
                                B_r\,dV\,\frac{dr}{r}.
\]
It is uniformly bounded and independent of \(t\). Since \(2\log(1/x)=\log t+\log 2\), the two integrals in (14) are respectively
\(\pi^6 x^6(\log t+\gamma_N+O(\sqrt x))\)
and \(\pi^6 x^6(-1+O(\sqrt x))\).

### 7. Normalization and the absolute response

Divide the two lines of (14) to get the second line of (1). For the first, the class density gives
\(j(t)=h_0(2\pi/t)^{3/2}(1+O(1/t))\).
For example in \(u=t(1-\cos r)\) it is a constant times \(t^{-3/2}\int_0^{2t} e^{-u}\sqrt u\,\sqrt{1-u/(2t)}\,du\), with relative error \(O(1/t)\) by bounding the omitted tail and \(1-\sqrt{1-z}\le z\). Raising to \(3W\) costs \(O(W/t)\) in log, negligible even after multiplication by \(\log t\). The leading factor after division is
\[
 16 h_0 (t/(2\pi))^{9/2} W^{3/2} D_N^{-3}\pi^6(2t)^{-3}
        =\frac{W^{3/2}t^{3/2}}{2^{9/2}\sqrt\pi\,D_N^3}.
\]
This proves (1).

For the strip and its double, the doubled time frequencies split into periodic and antiperiodic frequencies of the strip. With spatial momentum \(k\) on the side \(2b\), let
\[
 \cosh\omega_k=1+2\sum_{i=1}^3\sin^2(\pi k_i/(2b)),\qquad
       \Phi_b(2b)=\prod_{k\ne0}\tanh^2(b\omega_k/2).
\]
The complete products of section 3 give \(D_C/D_B^2=4/(b^2\Phi_b(2b))\). At zero spatial momentum this uses the antiperiodic product \(4\) and periodic reduced product \(b^2\), the latter by dividing \(z^b-1\) by \(z-1\) at one. At every nonzero spatial momentum use the ratio \((\cosh(b\omega_k)+1)/(\cosh(b\omega_k)-1)\). The product is bounded below uniformly by the summable logarithm estimate from \(b\omega_k\ge c|k|\) with centered representatives. The powers of \(b\) cancel since \(W_B=8b^4,\ W_C=2W_B\). This proves the cost in (2), with the more precise logarithmic term \(2\log(\log t+\gamma_B)-\log(\log t+\gamma_C)\) if desired. Finally, differentiating the exact finite integrals gives
\[
 tK_b'=t\mathbb E_C S-2t\mathbb E_B S
       =\tfrac32+\frac2{\log t+\gamma_B}
                    -\frac1{\log t+\gamma_C}+O(t^{-\epsilon}),
\]
as claimed. The coefficient at order \(1/\log t\) in the cost after subtracting the leading logarithms and the aspect constant is \(2\gamma_B-\gamma_C\). The coefficient at order \(1/(\log t)^2\) in the scaled slope is its negative, obtained by expanding the exact inserted estimate.

### 8. Relation to earlier work

YM-R81, *Four nearly commuting SU(2) holonomies*, estimates the logarithm at fixed size. YM-R83d, *Absolute critical prefactor for the periodic SU(2) Wilson transfer*, sections on the anchored chart, Gaussian determinants, fixed-box relative error and complete cover, gives the earlier fixed-size coefficient and product. The two changes in (3) are the translated transverse exponential and the weighted sign cover. The adjoint Fourier determinant and its shift estimate keep the full variation over commuting angles bounded. We derived the angular estimate with a centered insertion as well as the original weight. Two parallel Codex analyses checked the nonzero-mode determinant by the projected gauge derivative and the fiber product. No priority claim is made.

## Not done / not checked

GAP: \(t\ge b^{48}\) is a deliberately conservative hypothesis. A fixed length in continuum units has \(b\) proportional to the mesh denominator and \(t\) of logarithmic order in that denominator under the proposed running. The chart localization fails to reach that range. Equation (2) gives a large cost and positive slope only in a regime already too cold for the seed. It does not bound the signed integral through the small-cost interval, establish monotonicity at other parameters, or prove a physical mass gap.

## Resume here

Test the proof first at the angular walls, the zero-index omission and the two weighted integrals in (14). Any extension toward physical scales has to replace the step that uses a small **total** action in (8). A local mean action estimate alone does not justify that step.
