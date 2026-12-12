# YM-R390 | Two transports on the chart with separated frequencies

## Result

Use the four-dimensional periodic fundamental \(SU(2)\) Wilson setup and **fixed** allowed angular tuple \(a\) of YM-R373 (1). Use integer periods \(b\le N_i\le2b,\ W=\prod_i N_i\), counting norms, the ordinary mean-zero transverse slice \(\mathscr V\) of dimension \(q=9(W-1)\), and
\[
           \lambda=t^{-1/2},\quad r=t^{-1/8},\quad L=\log t,\quad
                        \sqrt t\le b\le t^{5/8}/L^6 .               \tag{1}
\]
The scaled coordinate \(x=v/\lambda\) ranges over the fixed product of the low and high domains in YM-R373 (2), denoted by \(\Omega\). The cut between the subspaces uses \(\rho_\infty(p)=\max_i|1-e^{\mathrm i p_i}|<r\) and \(\ge r\). Thus \(\|\lambda x_L\|_\infty<\epsilon_*/b\) and \(\|\lambda x_H\|_\infty<d_* r^2\). Write
\[
 \begin{aligned}
       V(x)&=\lambda^{-2}(S_a(\lambda x)-S_a(0))-j_a(\lambda x),
               & j_a(v)&=\log(J(a,v)/J(a,0)),\\
       Q&=S_a''(0)|_{\mathscr V},\qquad G=Q^{-1},\qquad g=N(0,G),
               & \mathcal I&=\frac{\int_\Omega e^{-V(x)}\,dx}
                           {(2\pi)^{q/2}/\sqrt{\det Q}}.
 \end{aligned}
\]
The positive scalar Laplacian \(D\) on the slice has symbol \(\rho_p^2=\sum_i|1-e^{\mathrm i p_i}|^2\). The inverse at zero is omitted in every slice operator. We write \(X\lesssim_* Y\) for \(|X|\le C L^C Y\) with fixed constants independent of the angular tuple, periods and \(t\). The exponent may increase in successive uses. In probability-norm bounds the constants can depend on the fixed moment order.

We propose a finite-volume second coefficient \(\delta_N(a)\) specified in (5) below such that
\[
 \boxed{\displaystyle
        \left|\log\mathcal I-\lambda^2 W\beta_N(a)-\lambda^4 W\delta_N(a)\right|
                   \lesssim_* W(\lambda^6+\lambda^8 b^2).}        \tag{2}
\]
The right side tends to zero uniformly on (1), since \(W\le16 b^4\) and even at \(b=t^{5/8}\) the two power bounds are \(C t^{-1/2}\) and \(C t^{-1/4}\). The first coefficient is that of YM-R360. The second is still evaluated at the actual periods and angle. A comparison of this second coefficient between boxes is an additional problem.

## Labels

**conjectured**. Paper argument conditional on the Gaussian Hessian cancellation of YM-R358, the one-transport calculations of YM-R359, the complement derivative estimates of YM-R369 and the conditional and marginal curvature estimates of YM-R373. No pointwise convexity of the whole potential is assumed. No measurements or formal replay. The calculation is for a local coordinate integral.

## Evidence

### 1. The coefficients and the order of the maps

Use the homogeneous Taylor terms \(S_j,J_j\) of the action and log Jacobian at zero, including factorials. Put
\[
 \begin{gathered}
 B=GD,\quad C_3=S_3,\quad H=C_3'',\quad R=S_4-J_2,\quad T=S_5-J_3,\\
 U(y)=B\int_0^\infty e^{-sD}\nabla C_3(e^{-sD}y)\,ds,\qquad Y=U',\\
 \Theta=R-\langle\nabla C_3,U\rangle
                  +\tfrac12\langle U,Q U\rangle+\tfrac12{\rm Tr}(Y^2),
             \qquad M=\mathbb E_g\Theta'' .
 \end{gathered}
\]
YM-R358 gives \(\langle Qy,U\rangle=C_3,\ {\rm div}\,U=0,\ \mathbb E_g\Theta=-W\beta_N(a)\) and
\[
                 cD\preceq Q\preceq CD,\qquad
                      \|M(p)\|\le C(\rho_p+1/b)\le C'\rho_p
                                                 \quad(p\ne0).     \tag{3}
\]
Here and below a matrix on a single frequency includes the direction and color slots. The ordinary slice projection and \(B\) commute with scalar heat. The bound on \(M\) is essential.

Let \(\Theta_4\) be the ordinary homogeneous quartic part of \(\Theta\). Normal ordering \(:\cdot:_g\) refers to the centered Gaussian \(g\), with every contraction computed in the variable \(y\), including any intervening linear maps. Define
\[
 \begin{aligned}
   K(y)&=B\int_0^\infty e^{-sD}:\nabla\Theta_4(e^{-sD}y):_g\,ds,
                                      & Z(y)&=K'(y),\\
   Q'&=Q+\lambda^2 M,\qquad G'=(Q')^{-1},& g'&=N(0,G').
 \end{aligned}                                                       \tag{4}
\]
The gradient in the integrand differentiates the argument before the heat substitution. The operator \(Q'\) is comparable to \(D\), since \(\lambda^2\|D^{-1/2}M D^{-1/2}\|\le C\lambda^2 b=o(1)\). All integrals defining polynomial coefficients are finite at each fixed box.

Set
\[
 \begin{aligned}
 P_5&=T-\langle\nabla R,U\rangle+\tfrac12 H[U,U]
                                      +\tfrac13{\rm Tr}(Y^3),\\
 P_6&=S_6-J_4-\langle\nabla T,U\rangle
                +\tfrac12 R''[U,U]-C_3(U)+\tfrac14{\rm Tr}(Y^4),\\
 A_6&=P_6+\tfrac12\langle K,QK\rangle
                  -\langle\nabla\Theta,K\rangle+\tfrac12{\rm Tr}(Z^2),\\
             W\delta_N(a)&=\tfrac14{\rm Tr}((GM)^2)-\mathbb E_g A_6 .
 \end{aligned}                                                       \tag{5}
\]
Subscripts on \(P_5,P_6,A_6\) indicate maximal degree in \(y\), and traces of powers are ordinary traces, with no adjoint inserted.

We will use
\[
 \begin{aligned}
   \Theta(y)&=\mathbb E_g\Theta+
        \tfrac12(\langle y,M y\rangle-{\rm Tr}(GM))+:\Theta_4(y):_g,\\
   \langle Q y,K(y)\rangle-{\rm div}\,K(y)&=:\Theta_4(y):_g .        \tag{6}
 \end{aligned}
\]
The first line is the Wick decomposition of an even polynomial of degree at most four. Differentiating twice and taking the Gaussian mean identifies the normal-ordered degree-two term. For the second, multiplication of a Wick polynomial by \(y_i\) gives its Wick product with \(y_i\) plus the contraction \(\sum_j G_{ij}\partial_j\) applied to the polynomial. This follows by differentiating the Gaussian exponential generating function. Contracting with \(Q\) subtracts exactly the divergence. The remaining Wick product in the integral is \(-\partial_s:\Theta_4(e^{-sD}y):_g\), since \(QB=D\). Integrate in \(s\) and use decay on the mean-zero slice. Normal ordering in (4) is still relative to \(g\) even when the test law is \(g'\).

Our trial point and residual are
\[
 \begin{aligned}
       w&=y-\lambda^2 K(y),\qquad x=w-\lambda U(w),\\
       \Lambda(y)&= V(x)-\tfrac12\langle y,Q' y\rangle
                -\log\det(I-\lambda Y(w))-\log\det(I-\lambda^2 Z(y)).
 \end{aligned}                                                       \tag{7}
\]
A cutoff in \(y\) below ensures both Jacobians are positive. The maps are applied in this order so that the first-map calculation of YM-R359 can be reused at \(w\).

### 2. Entropy comparison on the two coordinate spaces

We may shrink the high domain to \(\|x_H\|_\infty<L^2\) in scaled coordinates. The change of the log integral is \(O_m(t^{-m})\) for every fixed \(m\), uniformly in the low coordinate. Indeed the original high conditional means in YM-R373 (6) are \(o(1)\) in maximum norm and the centered tails are subgaussian with bounded coordinate scale. The complement has mass at most \(C W e^{-c L^4}\). Write \(\nu\) for the true probability on the shrunk product domain. The conditional high and marginal low estimates of YM-R373 (3) hold on this product as well. To verify the change, the high Hessian bound is unchanged, and the second derivative formula for the low log integral is a conditional mean of \(V''\) minus a conditional covariance of \(V'\). Both \(V'\) and \(V''\) have at most polynomial bounds throughout the old domain, by YM-R373 (4)–(5) and locality. The high tail therefore changes this low Hessian by \(O_m(t^{-m})\) in operator norm for each fixed \(m\), negligible relative to the smallest eigenvalue of \(D\). The two cutoffs on the high domain are independent of the low coordinate.

Let \(\sigma\) be any continuously differentiable test probability of compact support inside the shrunk product, with score \(g_\sigma=\nabla\log(d\sigma/d\nu)\) on its positive set. We claim
\[
    {\rm Ent}(\sigma\mid\nu)
       \lesssim_* \mathbb E_\sigma
          \left(\|D_L^{-1/2}g_{\sigma,L}\|^2
               +(1+\lambda^2 b^2)\|D_H^{-1/2}g_{\sigma,H}\|^2\right),
                                                                    \tag{8}
\]
where \(D_L,D_H\) denote restrictions to the low and high subspaces. Here is a proof including the boundary convention.

For a potential with Hessian \(\succeq cD_0\) on a bounded convex set and positive density up to its boundary, use YM-R359 (8) with metric \(D_0\). Its proof for compactly supported test densities also gives the same entropy inequality for a smooth positive tilt up to the boundary. Indeed in the triangular quantile proof the one-dimensional integration by parts inequalities can first be used with a common factor \(\varphi(d/\eta)\), where \(d\) is distance to the complement and \(\varphi\) is smooth nondecreasing, zero through \(1/2\), one from 1 onward. A compactly supported Lipschitz factor suffices by one-dimensional integration by parts on the fibers. The extra combined term is bounded above by \(C\int_{d<\eta}q\) for source density \(q\). At almost every point the inward gradient of \(d\) satisfies \(\langle\nabla d,T_0(x)-x\rangle\ge-d(x)\) for the quantile image in the closure, since \(d\) on a convex set is the infimum of its supporting half-space distances. Thus \(-q\langle\nabla\varphi(d/\eta),T_0-x\rangle\le Cq{\bf1}_{d<\eta}\). Let \(\eta\downarrow0\) after the log derivative and square-completion inequalities, using boundedness for the smooth positive tilt. In particular if \(F\) has \(\sup\|D_0^{-1/2}\nabla F\|\le M_0\), applying the inequality to the density tilted by \(e^{sF}\) and integrating the derivative of the log moment-generating function divided by \(s\) yields
\[
               \log\mathbb E e^{s(F-\mathbb E F)}
                                                  \le C s^2 M_0^2 .
\]
Jensen against a test density and optimization in \(s\) then control the difference of its mean of \(F\) from the reference mean by \(C M_0\) times the square root of relative entropy.

Apply these estimates to each high conditional. In the shrunk domain \(\|\lambda x\|_\infty\le C\lambda L^2\), since \(b\ge1/\lambda\). We have
\[
       \|D_H^{-1/2}V''_{HL}D_L^{-1/2}\|\lesssim_* \lambda b.        \tag{9}
\]
Indeed the constant Hessian \(Q\) has zero mixed block. The cubic difference has one first difference or an \(O(1/b)\) coefficient as in YM-R373 (10). Move any difference on the field onto the two tests by summation by parts. The two inverse-gradient inputs have second norms at most \(C/r,C b\), and their gradients have bounded second norm. This gives (9) for the cubic contribution. Higher action terms by locality cost \(C(\lambda L^2)^2 b/r\), and the log Jacobian costs \(C\lambda^2 b/r\) by YM-R373 (5). These fit (9).

For a unit low test \(h\), apply the preceding mean comparison to \(F=\partial_{D_L^{-1/2}h} V\) as a function of the high coordinate at fixed low point. Its conditional gradient bound is (9). Taking the supremum over \(h\) controls the dual low norm of the difference of conditional means of \(\nabla_L V\) by \(C L^C\lambda b\) times the square root of the conditional relative entropy. The low marginal score equals the conditional mean under \(\sigma\) of \(g_{\sigma,L}\) minus that difference. This follows by differentiating the two marginal densities on a fixed high domain. Use the marginal entropy inequality in the low metric, Jensen on the conditional score, and the high conditional entropy inequality in the high metric. The chain rule for relative entropy gives (8). One can discard zero marginal-density points and take the bound trivially if the score cost is infinite. This argument never applies the pointwise Hessian criterion to the full density.

### 3. Gaussian estimates on frequency shells

Use smooth real even multipliers \(P_R\) forming a partition of the nonzero ordinary frequencies with dyadic radii \(R\) from order \(1/b\) to order one. Their supports have \(cR\le\rho_p\le C R\), with fixed factors. A final bounded number of lowest modes may be handled by bounded individual multipliers. These auxiliary dyadic shells are independent of the choice of sharp cut in the product domain. Write
\[
                        \mathcal N(f)=\max_R R^{-1}\|P_R f\|_\infty
\]
for a mean-zero array. We use the following elementary multiplier estimates.

* Each smooth shell multiplier bounded by \(A\), with derivatives through order six at most \(C_j A R^{-j}\), has counting convolution kernel of first norm \(C A\), and row and column second norms \(C A R^2\). Indeed summation by parts on the grid gives kernel \(C A R^4(1+R d)^{-6}\) in maximum circular distance \(d\) as in YM-R373 Section 2. The lowest individual modes use the Fourier formula directly. Scalar heat \(e^{-sD}\) on such a shell adds the factor \(C e^{-c s R^2}\), absorbing the derivative powers of \(s R^2\) by a smaller exponential. A spatial difference adds \(C R\).
* The ordinary projection and \(B\) use \(A=1\) up to a fixed constant on each shell, and \(Q\) uses \(A=R^2\), extending by zero off the slice. These symbol estimates follow from YM-R359 Section 2 and its treatment of the bounded number of modes below \(C_1/b\). The number of shells is \(O(L)\). All estimates with a smooth frequency enlargement by a fixed factor use the same bounds.

We will evaluate polynomials at a centered translation-invariant Gaussian \(y\) on \(\mathscr V\) whose covariance satisfies
\[
                     {\rm Cov}(\widehat y(p))\preceq C\rho_p^{-2} I .
                                                                    \tag{10}
\]
This includes \(g,g'\). For a translation-equivariant slice polynomial \(X\) of fixed degree with \(\mathbb E|\widehat X(p)|^2\lesssim_* \rho_p^{-2}\), we have \(\mathcal N(X)\lesssim_*1\) in every fixed finite probability norm. Indeed by translation invariance and shell counting the second norm of each coordinate of \(P_R X\) is at most \(C L^C R\). To take maxima one may use the Gaussian moment estimate at order comparable to \(L\). For a polynomial of degree \(d\) its \(2m\)-th norm is at most \(C_d(1+m)^{d/2}\) times its second norm. Expand in Wick tensors after whitening, as in YM-R359 Section 4. The contractions between \(2m\) factors have at most \((2md)^{md}\) pairings for each selection of degrees, the selections number at most \((d+1)^{2m}\), and repeated Cauchy bounds each contraction by the product of the tensor norms. This proves the estimate with a constant depending on \(d\). The maximum over polynomially many coordinates and shells changes the bound by only a fixed factor when \(m=\lceil C L\rceil\).

With (10), the Wick sums of YM-R359 (15) and YM-R361 (7)–(9) apply to the same polynomials, since only the frequency covariance upper bound and translation invariance are used there. In particular
\[
        \mathcal N(y)+\mathcal N(U(y))+\mathcal N(\nabla C_3(y))
               +\mathcal N(\nabla R(y))+\mathcal N(H(y)U(y))
                                                         \lesssim_* 1          \tag{11}
\]
in every fixed finite probability norm. To recall the estimates, the cubic action vertex on a frequency triple is bounded by the sum of its lengths times a fixed constant, after stripping the unitary normalization. At the current angle the additional \(C/b\) is absorbed by any nonzero length. The divided vertex of \(U''\) costs the reciprocal of the largest length because its heat denominator is the sum of the three squared lengths. At output \(k\ne0\) the quadratic covariance sum is bounded by
\[
   C W^{-1}\sum_{p+q'=k}
      \frac{\rho_p^{-2}\rho_{q'}^{-2}}{(\rho_p+\rho_{q'})^2}
                                                    \le C'\rho_k^{-2}
\]
by splitting at \(\rho_p=2\rho_k\). In \(H U\) or the cubic part of \(\nabla R\), an internal contraction leaves a linear coefficient bounded by the normalized inverse-cube sum. The fully crossing contractions cost at most
\[
       C W^{-2}\sum_{p+q'+l=k}\rho_p^{-2}\rho_{q'}^{-3}\rho_l^{-3}
                                                     \le C'\rho_k^{-2}.
\]
At least one length is at least \(\rho_k/3\). Remove two inverse powers there and use Hölder on any remaining linked inverse powers two and one. All sums above omit zero internal modes. The linear part from \(J_2\) uses a bounded multiplier by YM-R373 (5). This proves the required version of (11).

We also use the following deterministic consequences. If \(\mathcal N(f)\lesssim_*1\) then
\[
 \begin{aligned}
     \|Y(f)\|_{2\to2}+\|Y(f)\|_{\infty\to\infty}&\lesssim_*1,\\
               \|Y(h)\|_{\rm HS}&\le C\|h\|_2 ,\\
       |\langle f,U''[h,h']\rangle|&\lesssim_*
                                              \|h\|_2\|h'\|_2 .     \tag{12}
 \end{aligned}
\]
In the last estimate \(B\) is on the output of \(U''\), and can be moved onto \(f\) before estimating a symmetric divided tensor. The middle estimate is YM-R359 (13). For the other two, split the three slots into shells of maximal radius \(H_0\). The undivided local cubic form is a sum of translated products with a first difference on one input or an \(O(1/b)\) coefficient. On shells each costs at most \(C H_0\) times the product bound in Hölder norms, using the multiplier estimates above on the differentiated slot. The heat denominator supplies \(C/H_0^2\). Hence the divided trilinear form costs \(C/H_0\) times the norm product with one maximum norm and two second norms. For the maximum-norm output use the same local multiplication followed by the projected output kernel of bounded first norm on its shell. The \(f\) slot pays the inverse power since its maximum norm is \(\lesssim_* H_0\). Summing all shells costs fixed powers of \(L\). All such dyadic estimates below follow by keeping the heat integrals until after the corresponding norm bound. Products of slot factors \(e^{-c s R_i^2}\) integrate to \(C/(\sum R_i^2)\) for each denominator. This avoids requiring an absolute kernel estimate from a pointwise symbol bound alone.

### 4. Bounds on the second transport

We establish the following estimates:
\[
 \begin{aligned}
     \|K(y)\|_\infty&\lesssim_* 1,\qquad
           \|Z(y)\|_{2\to2}\lesssim_* b,\qquad
              \|Z'(y)[h]\|_{\rm HS}\lesssim_*\|h\|_2
                               &&\text{if }\mathcal N(y)\lesssim_*1,\\
          \|Z(y)\|_{2\to2}&\lesssim_*1
                      &&\text{in each fixed probability norm under (10)} .
 \end{aligned}                                                       \tag{13}
\]
In the first line powers of \(L\) may depend on the fixed powers allowed in \(\mathcal N(y)\). The deterministic and probability bounds on \(Z\) play different roles.

Here are the shell details. For the ordinary multilinear fourth tensor of \(\Theta_4\), group the four external radii in decreasing order, writing \(H_0\) for the largest and \(A_0\) for the third largest. The second is comparable to \(H_0\) on a nonzero term by frequency addition. In a product of two cubic vertices also split the internal frequency into shells of radius \(J\), omitting zero. The terms have the following bounds before the additional denominator in (4).

* The local fourth action term costs \(C\).
* For \(\langle \nabla C_3,U\rangle\), the ordinary vertex costs at most \(C H_0\). The divided vertex costs \(C/H_2\), where \(H_2\) is the maximum of its two external radii and \(J\). This is at most \(C/A_0\) since any two external slots include a radius at least \(A_0\).
* For \(\langle U,Q U\rangle\), the two divided vertices cost reciprocals of their corresponding maxima, while the internal \(Q\) contributes \(C J^2\). Their product is bounded.

The extra heat integral in (4) costs \(C/H_0^2\), so the worst factor for the resulting four-slot form is
\[
                                  C/(H_0 A_0).                      \tag{14}
\]
All these factors apply with an output tested against a second norm and one further second norm, remaining slots in maximum norm. They also apply for maximum-norm output and the other three slots in maximum norm. Indeed after the individual linear multipliers there is either one local product or two local products coupled by an internal convolution on the shell \(J\). If the two second-norm slots are at one vertex, put their product in first norm and the other vertex in maximum norm. If split, put both products in second norm. Bounded shifts, adjoints and fixed projections preserve the estimates. As in (12), factors on heat integrals are taken before integration, and derivatives of the cubic are estimated in the slot where the first difference lies.

Three field entries with \(\mathcal N(y)\lesssim_*1\) pay the factor (14) in the maximum-norm estimate of \(K\): the product of their radii is at most \(C H_0^2 A_0\le C' H_0 A_0\), since one has radius no larger than \(A_0\) and \(H_0\) is bounded on the lattice. The Wick linear correction uses the identical estimate with two entries taken from an independent \(g\) and averaged. For \(Z\), two field entries leave at worst \(C H_0/A_0\le C b\), also for the Wick correction.

For the Hilbert–Schmidt estimate of \(Z'[h]\), a shell contribution contains the input \(h\) in second norm, one \(y\) of radius \(R_y\) in maximum norm and the two matrix slots of radii \(R_i,R_j\). The bound is
\[
     C\,\frac{\min(R_i,R_j)^2}{H_0 A_0}
                               \|h\|_2\|P_{R_y}y\|_\infty .
\]
To see the additional numerator, in a local product use the row second norm of the operator on the smaller matrix slot, \(C\min(R_i,R_j)^2\) after extracting all scalar factors. Squaring the matrix entries with that row bound and the other matrix operator bounded on the second norm gives the Hilbert–Schmidt estimate. More explicitly \(\|\operatorname{diag}(u) B_1\|_{\rm HS}\le\|u\|_2\sup_x\|B_1(x,\cdot)\|_2\). For two vertices, if the matrix slots are on the same vertex, the product of \(h,y\) is transmitted by the bounded second-norm internal operator. If they are split, the matrix up to transpose has the form
\[
           B_1^* \operatorname{diag}(h') B_2
                        \operatorname{diag}(y') B_3
\]
in scalar components, with the already extracted shell factors. The row second norm of \(B_2\operatorname{diag}(y') B_3\) is bounded by the row first norm of \(B_2\) times \(\|y'\|_\infty\) times the row second norm of \(B_3\). Alternatively take the row second norm of \(B_1\) and use operator norms on the other side. This gives the smaller factor in either case. Now
\(\min(R_i,R_j)^2 R_y/(H_0 A_0)\le C\).
If a matrix slot is at most \(A_0\), use \(R_y\le H_0\). Otherwise both largest slots are matrix slots and \(R_y\le A_0\). Wick linear terms vanish upon differentiating twice. Summation proves the last assertion of the first line of (13).

To get the final line of (13), reconsider \(Z\) with \(y\) Gaussian satisfying (10). The local and two-divided-vertex terms already have factor \(C/H_0^2\), paid by the two field radii. In the remaining term \(C/(H_0 H_2)\), if the divided vertex contains a field, its radius pays \(H_2\) in the sense that this radius is at most \(H_2\), and the other is at most \(H_0\). If it contains no field and \(H_2\) is comparable to \(H_0\) the same conclusion holds. The only case left has both field entries on the ordinary vertex at radii comparable to \(H_0\), and both matrix test entries on the divided vertex at much smaller radii. The internal frequency has \(J\le H_2\). It is nonzero.

For this last case, keep the heat times fixed and extract the same scalar bounds as before, including the \(H_0\) factor paying for any first difference. The two field inputs at the ordinary vertex are linear multipliers of the same Gaussian with symbols bounded by constants on shells of size \(H_0\). After local multiplication and projection to the internal shell \(J\), the maximum norm of this product is \(\lesssim_* J^2\) in every fixed probability norm. Indeed the nonzero output Fourier variance of the product is at most
\[
          C W^{-1}\sum_{p:\,\rho_p\asymp H_0,\
                                  \rho_{k-p}\asymp H_0} H_0^{-4}
                                                                \le C .
\]
Wick contraction of both entries in a single product gives only frequency zero, absent on the internal shell. The bound follows by shell counting, then the fixed-degree Gaussian maximum estimate in Section 3. It holds with the same constants for the normalized heat multipliers at each heat time. Use a slightly enlarged smooth projection to this shell before the remaining internal multiplier, retaining its first-norm bound. For each realization the product at the two matrix slots has first norm bounded by a constant for **all** unit tests at once, by Cauchy in the two second norms. Thus the random maximum norm of the projected product bounds the operator norm before any probability average. Taking the probability norm **before** the heat integrations by the triangle inequality gives total cost at most \(C L^C J^2/(H_0 H_2)\lesssim_*1\). The Wick correction in this case couples a mean at frequency zero to the omitted internal mode and vanishes. In every other case it obeys the previous field bounds with the Gaussian pair averaged. This completes (13). The gain here uses a projected random product in the dangerous arrangement of the two high slots.

### 5. Derivative estimates for the residual polynomials

We collect several estimates for the polynomial terms of (5). At a Gaussian point \(y\) as in (10), and at \(w_\theta=y-\theta\lambda^2 K(y)\), \(0\le\theta\le1\), we have in every fixed probability norm
\[
 \begin{aligned}
   \|\nabla\Theta(w_\theta)\|_2+
   \|\nabla P_5(w_\theta)\|_2+\|\nabla P_6(w_\theta)\|_2
                                                   &\lesssim_* \sqrt W,\\
       \|\Theta''(w_\theta)\|+\|P_5''(w_\theta)\|  &\lesssim_*1,\\
                        \|\nabla A_6(y)\|_2      &\lesssim_* \sqrt W .
 \end{aligned}                                                       \tag{15}
\]
Here the second derivatives are in ordinary unweighted operator norm. First, (11) and the deterministic bounds of (12)–(13), which are polynomial in the displayed field bounds, give
\[
   \mathcal N(w_\theta)+\|w_\theta\|_\infty
       +\|U(w_\theta)\|_\infty+\|Y(w_\theta)\|_{2\to2}\lesssim_*1
\]
in fixed probability norms. Indeed \(\mathcal N(f)\le C b\|f\|_\infty\) by the shell first norms and \(\lambda^2 b=o(1)\). Also \(\|U(w_\theta)-U(y)\|_\infty\lesssim_*\lambda^2\) by applying (12) on the segment. Consequently (11) is valid with \(w_\theta\) in place of \(y\). For the local products in the listed gradients the change costs \(O_*(\lambda^2)\) in maximum norm before projection, and projection costs at most a logarithm by the shell bounds. The linear map \(J_2''\) is also bounded in maximum norm by the order-two closed row estimate YM-R351 (15)–(16) at zero before projection. Thus the changes in \(\mathcal N\) are \(\lesssim_* b\lambda^2\). The same \(\mathcal N\) bound holds for \(Q U(w_\theta)\) by (11) and the bounded shell multipliers.

For the action terms use bounded incidence and derivatives, yielding \(O_*(\sqrt W)\) on one free second-norm slot and \(O_*(1)\) on two, with all other entries bounded in maximum norm. For the scalar Jacobian polynomials \(J_j,\ 2\le j\le4\), the identical bounds follow by cycling the fixed-row trace weights in YM-R359 (18) at zero and applying Cauchy on the two tested slots. The possible logarithm is allowed. For \(U\) use (12) on its first derivative. For traces \({\rm Tr}(Y^j)\) with \(2\le j\le4\), differentiating once costs at most \(C\sqrt W\|Y\|^{j-1}\|h\|_2\) in direction \(h\), by the Hilbert–Schmidt bound on \(Y(h)\). Two derivatives cost at most \(C\|Y\|^{j-2}\|h\|_2\|h'\|_2\) by taking the two differentiated factors in Hilbert–Schmidt norm. These arguments give the first line of (15).

For the second line, differentiating a term twice can introduce \(U''[h,h']\) paired with \(\nabla C_3,\ Q U,\ \nabla R\) or \(H U\). All these inputs obey the required \(\mathcal N\) bound, so (12) applies to that pairing. All other terms have at most two second-norm slots of tests or their images by \(Y\), and the same local, row and trace estimates apply. For the third line use (13) in addition. The derivative of \(\langle\nabla\Theta,K\rangle\) costs \(\|\Theta''\|\|K\|_2+\|Z\|\|\nabla\Theta\|_2\), and the derivative of \({\rm Tr}(Z^2)\) in direction \(h\) costs at most \(2\sqrt q\|Z\|\|Z'[h]\|_{\rm HS}\). This proves (15).

One gain in the low-frequency score will be needed:
\[
            \mathbb E_{g'}\|D^{-1/2}\nabla P_5(y)\|_2^2
                                                           \lesssim_* W .       \tag{16}
\]
The gradient has zero mean because it is translation equivariant with values in the mean-zero slice. Gaussian variance on each entry of the weighted gradient, with \(G'\preceq C D^{-1}\), bounds the left by \(C\mathbb E_{g'}\|D^{-1/2}P_5''D^{-1/2}\|_{\rm HS}^2\). The latter is at most \(C\,{\rm Tr}(D^{-2})\,\mathbb E\|P_5''\|^2\) by Schatten Hölder, or by using \(2d_i d_j\le d_i^2+d_j^2\) on the inverse eigenvalues in each matrix-entry square. Apply (15) and \({\rm Tr}(D^{-2})\le C W L\). This step uses only Gaussian variance and the Hessian of the odd residual polynomial.

### 6. The cutoff and injectivity

On the Gaussian space take a smooth even cutoff \(\chi\) formed as a product over scalar entries of all \(P_R y\), equal to one for each absolute entry through \(L R\) and zero if any reaches \(2 L R\), with values in \([0,1]\). Pair conjugate frequencies in the real multipliers. By (10) each Gaussian entry has standard deviation at most \(C R\), so \(\mathbb E_{g'}(1-\chi^2)=O_m(t^{-m})\) for each fixed \(m\). The gradient of the cutoff is supported in this tail and its uniform second norm is bounded by a fixed polynomial in \(t\), since \(W\), the number of shells and reciprocal radii have polynomial bounds. Set \(Z_\chi=\mathbb E_{g'}\chi^2\), \(dg'_\chi=\chi^2 dg'/Z_\chi\).

The support is contained in an open bounded convex set given by the same coordinate bounds with \(3 L R\). There \(\mathcal N(y)\le C L\), so \(\|y\|_\infty\le C L\). By (13), \(K\) has maximum norm \(\lesssim_*1\) and \(\lambda^2\|Z\|\lesssim_* \lambda^2 b=o(1)\) deterministically there. Thus \(y\mapsto w\) is injective with positive Jacobian and inverse derivative norm at most two for large \(t\). Its image lies in the analogous convex set with \(4 L R\), since \(\lambda^2\|K\|_\infty=o(1/b)\). On that set (12) gives \(\lambda\|Y(w)\|\lesssim_*\lambda=o(1)\), so the second map is also injective with positive Jacobian. On the cutoff support
\[
        \|(dx/dy)^{-1}\|\le4,\qquad
                  \|(dx/dy)^{-1}-I\|
                            \lesssim_* \lambda                     \tag{17}
\]
where the second estimate holds in every fixed probability norm under \(g'_\chi\) by the **random** bound on \(Z\) from (13). All nonnegative moment estimates pass to \(g'_\chi\) with at most the factor \(1/Z_\chi\).

The image of this support lies strictly inside the shrunk product domain. In fact \(\|x-y\|_\infty\lesssim_* \lambda\) by (12)–(13) and \(U(w)=Y(w)w/2\). The sharp low projector has first kernel norm \(O(L^4)\) on the ordinary slice by YM-R379 Section 3. On \(y\) only dyadic shells with \(R\le C r\) can contribute to the sharp low projection. Thus
\[
      \|x_L\|_\infty\le C L^5 r+C L^C\lambda,\qquad
                 \|x_H\|_\infty\le C L+C L^5 r+C L^C\lambda .
\]
In the first term \(C L^5 r b\lambda\le C/L\) with this fixed fifth power, and \(C L^C b\lambda^2=o(1)\). Thus the low constraint is strict eventually and the high bound is \(o(L^2)\). The image law \(\sigma\) of \(g'_\chi\) under (7) therefore has a continuously differentiable compactly supported density in the shrunk domain. No transport onto the entire target domain is required.

### 7. The first map and its determinant remainder

For a temporary real parameter \(\alpha\) with \(|\alpha|\le\lambda\) keep \(f=w\) fixed and put
\[
 \begin{aligned}
   v_\alpha&=\alpha f-\alpha^2 U(f),\\
   \Psi_\alpha(f)
     &=\alpha^{-2}(S_a(v_\alpha)-S_a(0))-j_a(v_\alpha)
           -\tfrac12\langle f,Q f\rangle-\log\det(I-\alpha Y(f)).
 \end{aligned}
\]
Extend smoothly at zero. Both the action and the chart volume density are translation invariant for fixed \(a\). For the latter use the constant change of pinned to mean-zero columns and shear of YM-R360 (3). Thus \(J_1\) as well as the first action derivative vanishes on the ordinary mean-zero slice. For the points on the cutoff, in every fixed probability norm under \(g'_\chi\),
\[
 \begin{aligned}
   \Psi_\lambda(f)
     &=\lambda^2\Theta(f)+\lambda^3 P_5(f)
               +\lambda^4 P_6(f)+\lambda^5 P_7(f)+E_6(f),
                               & |E_6(f)|&\lesssim_* \lambda^6 W,\\
 \|\nabla_f(\Psi_\lambda-\lambda^2\Theta-\lambda^3 P_5)(f)\|_2
                                              &\lesssim_* \lambda^4\sqrt W .
 \end{aligned}                                                       \tag{18}
\]
Here \(P_7\) is the coefficient defined by Taylor expansion in \(\alpha\). It is odd in \(f\) since \(\Psi_{-\alpha}(-f)=\Psi_\alpha(f)\). To see the lower coefficients, the quadratic action contributes \(-\alpha C_3(f)+\alpha^2\langle U,Q U\rangle/2\) after subtraction. The cubic contributes
\(\alpha C_3-\alpha^2\langle\nabla C_3,U\rangle+\alpha^3 H[U,U]/2-\alpha^4 C_3(U)\).
The next terms are the expansions of \(\alpha^2 R(f-\alpha U)\), \(\alpha^3 T(f-\alpha U)\), and \(\alpha^4(S_6-J_4)(f-\alpha U)\). The transport log determinant supplies the trace powers with positive signs and \({\rm Tr}\,Y=0\). This gives (5).

For the scalar and derivative remainder of the action, the local Taylor formula in \(\alpha\) applies with bounded derivatives of all required fixed orders and \(\|f\|_\infty+\|U(f)\|_\infty\lesssim_*1\). The first derivative of the action at zero vanishes on the slice, so one may subtract its ambient linear form on \(v_\alpha\) before dividing by \(\alpha^2\). For the sixth derivative after division, for example, use the integral remainder after subtracting the constant and linear terms, with the two copies of \(v_\alpha/\alpha=f-\alpha U(f)\) in the second derivative of the action. Bounded incidence costs \(C L^C W\). One free derivative in \(f\) costs \(C L^C\sqrt W\) on a unit input, since \(Y(f)\) is bounded up to logarithms. The same scalar and derivative estimates for the first transport log determinant follow from (12), the bounded inverse of \(I-\alpha Y(f)\), and the trace bounds in Section 5.

We give details for the gauge determinant, where absolute walk sums alone can lose a power of the width. Use the factored complement formula of YM-R373 (4), with the notation \(M_a(v),P_E,B_0,B_{\rm ang}\) there. The site input has mean zero and the ordinary constant columns are retained. In that formula \(C(v)\) is the local even analytic factor \(C(v_e)=({\rm ad}(v_e)/2)\coth({\rm ad}(v_e)/2)\) and \(A(v)={\rm ad}(v)\). Thus
\[
 M_a(v)=I_E+P_E\big(C(v)-I+A(v)B_0+
                           (C(v)+A(v)/2)B_{\rm ang}\big)|_E .
\]
The matrix \(M_a(0)\) has uniformly bounded inverse, \(\|B_{\rm ang}\|\le C b|a|\le C'\), and \(B_0P_E,B_{\rm ang}P_E\) have uniformly bounded row second norms. For any \(u\in\mathscr V\) the co-closed estimate of YM-R369 Section 3 applied to each dyadic shell gives
\[
            \|P_E A(u)B_0|_E\|\le C\sum_R R^{-1}\|P_R u\|_\infty
                                                    \le C' L\,\mathcal N(u).
                                                                    \tag{19}
\]
Indeed at a shell of radius \(R\), the field is high relative to a threshold \(cR\) in maximum coordinate frequency. The pairing of two site gradients at frequencies below \(cR/3\) vanishes, the other pairs are bounded by moving the high frequency into the undifferenced test using \(d^*u=0\), and the constant input and output blocks obey the same bound. For a shell of order one reduce the threshold by a fixed factor if needed. This is the linear part of the complement estimate and does not need a small field hypothesis.

At \(v=v_\alpha\), \(\mathcal N(f)\le C L\) up to fixed factors on the enlarged cutoff set, and the crude deterministic bound \(\mathcal N(U(f))\lesssim_* b\) follows from its maximum norm. Consequently
\(\|M_a(v_\alpha)-M_a(0)\|\lesssim_* \lambda+\lambda^2 b=o(1)\)
deterministically, so the inverse exists uniformly through the Taylor segments. For the Taylor derivatives use instead \(\mathcal N(U(f))\lesssim_*1\) in every fixed probability norm, proved in Section 5 for \(f=w_\theta\). By (19) the first through sixth \(\alpha\)-derivatives of \(M_a(v_\alpha)\) have operator norm \(\lesssim_*1\) in these probability norms, uniformly for \(|\alpha|\le\lambda\). This also uses smooth bounded derivatives of the local \(C(v)\) factors and boundedness of \(B_{\rm ang}\).

With an additional \(f\)-direction derivative on any such matrix, including order zero in \(\alpha\), its nuclear norm is \(\lesssim_*\sqrt W\) on a unit direction \(h\). In fact the differentiated local coefficient carries \(h\) or \(Y(f)h\), of bounded second norm up to logarithms, times bounded field factors up to logarithms. Before the left projection, each such local row multiplies the identity or a fixed matrix of bounded row second norm. Summing the rank-bounded row nuclear costs gives the stated factor by Cauchy. Thus all scalar log determinant derivatives through order six in \(\alpha\) cost \(\lesssim_* W\), by differentiating traces with the uniformly bounded inverse. The extra \(f\) derivative through order four in \(\alpha\) costs \(\lesssim_*\sqrt W\) in the dual of the ordinary second norm, since one nuclear factor suffices in the trace. The local exponential determinants factored out in YM-R373 have the same estimates by locality. Applying the integral Taylor remainders through degree five for the value and degree three for the gradient proves (18). All probability estimates here use only finitely many products of fixed moments by Hölder. No derivative of the cutoff law or of a changing domain is taken.

### 8. The second map, residual cost and normalization

Use (18) at \(w=y-\lambda^2K(y)\) in (7). The remaining quadratic expression is
\[
 \tfrac12\langle w,Qw\rangle-\tfrac12\langle y,Q'y\rangle
      =-\lambda^2\langle Qy,K\rangle
           -\tfrac12\lambda^2\langle y,M y\rangle
           +\tfrac12\lambda^4\langle K,Q K\rangle .
\]
Also, in all fixed probability norms on the cutoff,
\[
 \begin{aligned}
    -\log\det(I-\lambda^2 Z)
       &=\lambda^2{\rm Tr}\,Z+\tfrac12\lambda^4{\rm Tr}(Z^2)
                                                   +O_*(\lambda^6 W),\\
    \|\nabla(-\log\det(I-\lambda^2 Z)-\lambda^2{\rm Tr}\,Z)\|_2
                                    &\lesssim_* \lambda^4\sqrt W.
 \end{aligned}
\]
The first follows by the inverse bound and (13). For the second estimate the directional derivative is
\(\lambda^4{\rm Tr}((I-\lambda^2 Z)^{-1} Z Z'[h])\), controlled by (13) and Hilbert–Schmidt Cauchy. Here \(O_*\) denotes the same fixed powers of \(L\) as \(\lesssim_*\).

The order-two terms in \(\Lambda\) now give the constant
\[
                   \lambda^2 c_2,\qquad
                       c_2=\mathbb E_g\Theta-\tfrac12{\rm Tr}(GM),
\]
by (6), using \({\rm div}\,K={\rm Tr}\,Z\). For the expectation, both odd polynomials \(P_5(w),P_7(w)\) have zero mean because \(w\) is odd and the cutoff Gaussian is even. By (13), (15), integration along \(w_\theta\) gives
\[
 \begin{aligned}
  \|\Theta(w)-\Theta(y)+\lambda^2\langle\nabla\Theta(y),K(y)\rangle
                                        \|_{L^1(g'_\chi)}&\lesssim_* \lambda^4 W,\\
        \|P_6(w)-P_6(y)\|_{L^1(g'_\chi)}&\lesssim_* \lambda^2 W.
 \end{aligned}
\]
Consequently
\[
           \mathbb E_{g'_\chi}\Lambda
                   =\lambda^2 c_2+\lambda^4\mathbb E_g A_6
                                             +O_*(\lambda^6 W).     \tag{20}
\]
To justify the last change of Gaussian, first remove the cutoff from the polynomial \(A_6\) by Cauchy and its superpolynomial Gaussian tail estimate. All fixed polynomial expressions here have at most polynomial growth in \(t\) in second probability norm, since their Fourier sums have bounded depth, all denominators cost at most fixed powers of \(b\), and the Gaussian entries have bounded fixed moments. Couple \(y=(Q)^{-1/2}\xi\) and \(y'=(Q')^{-1/2}\xi\) with the same standard real Gaussian. On a nonzero frequency the operator difference of the two inverse square roots has norm \(C\lambda^2\rho_p^{-2}\) by (3). Indeed for positive matrices comparable to \(\rho_p^2 I\), the resolvent representation
\[
    X^{-1/2}=\pi^{-1}\int_0^\infty u^{-1/2}(X+u)^{-1}\,du
\]
follows by scalar diagonalization and gives a difference bound \(C\rho_p^{-3}\|\Delta X\|\). Hence \(\mathbb E\|y-y'\|_2^2\le C\lambda^4 W L\). Keep Wick ordering in \(K\) relative to \(g\) throughout. Every intermediate point of the coupled segment satisfies (10), so (15) and integration along this segment give \(|\mathbb E_{g'} A_6-\mathbb E_g A_6|\lesssim_* \lambda^2 W\), proving (20).

For the gradient keep only the cubic order after (6). In every fixed probability norm on the cutoff,
\[
                   \|\nabla_y\Lambda-\lambda^3\nabla P_5(y)\|_2
                                                 \lesssim_* \lambda^4\sqrt W .
                                                                    \tag{21}
\]
Indeed the gradient of \(\Theta(w)-\Theta(y)\) is bounded by
\[
   \lambda^2\left(\|K(y)\|_2\int_0^1\|\Theta''(w_\theta)\|\,d\theta
                    +\|Z(y)\|\,\|\nabla\Theta(w)\|_2\right),
\]
and the same holds for \(P_5(w)-P_5(y)\) with its own derivatives. The bounds of (13), (15), (18) and the differentiated determinant estimate above suffice, using also the derivative of \(\tfrac12\langle K,QK\rangle\). The bounds on the full Hessians of the polynomials here are unweighted. The order-three term itself has the sharper dual estimate (16).

The score in the target coordinates on the positive test density is
\[
            g_\sigma(x)= (dx/dy)^{-T}
                                \big(\nabla_y\Lambda+2\nabla_y\log\chi\big).
\]
The cutoff contribution to (8) is \(O_m(t^{-m})\) for every \(m\), since the test density contains \(\chi^2\), (17) gives a uniform inverse bound, and the derivative is supported in the cutoff tail. Put \(A=(dx/dy)^{-1}\). The error after dropping the cutoff score is
\[
 A^*(\nabla\Lambda-\lambda^3\nabla P_5)+\lambda^3(A^*-I)\nabla P_5 .
\]
Use the deterministic inverse bound for the first summand and the fixed fourth probability norm bound for the second factor \(A-I\) against the fourth norm of the gradient. In particular the latter inverse difference is small in probability norms, with no deterministic \(O_*(\lambda)\) assertion. For the rest use (17), (21) and \(\|\nabla P_5\|_{L^4(g'_\chi,\ell^2)}\lesssim_*\sqrt W\). Thus the unweighted second norm of the difference from \(\lambda^3\nabla P_5(y)\) is \(\lesssim_* \lambda^4\sqrt W\), after discarding the cutoff term just estimated. The leading gradient itself costs at most \(C L^C\lambda^6 W(1+\lambda^2 b^2)\) in (8), by (16). The remaining error costs at most
\[
                 C L^C\lambda^8 W\big(b^2+(1+\lambda^2 b^2)r^{-2}\big)
                                                   \lesssim_* \lambda^8 W b^2
\]
by the two inverse bounds, \(br\ge1\) and \(\lambda/r\le1\). Therefore
\[
                   0\le{\rm Ent}(\sigma\mid\nu)
                                    \lesssim_* W(\lambda^6+\lambda^8 b^2).
                                                                    \tag{22}
\]

Write \(Z_g,Z_{g'}\) for the respective unnormalized Gaussian integrals and \(Z_\nu\) for the true integral on the shrunk product. Substitution in the entropy gives
\[
   {\rm Ent}(\sigma\mid\nu)
        =\log(Z_\nu/Z_{g'})-\log Z_\chi
                                +\mathbb E_{g'_\chi}(\Lambda+2\log\chi).
\]
Both cutoff terms cost \(O_m(t^{-m})\), since \(u^2|\log u|\) is bounded on \([0,1]\) and \(\chi=1\) except on the stated tail. Also
\[
   \log(Z_{g'}/Z_g)=
       -\tfrac12\lambda^2{\rm Tr}(GM)
          +\tfrac14\lambda^4{\rm Tr}((GM)^2)+O(\lambda^6 W).
\]
Indeed \(G^{1/2}M G^{1/2}\) has norm at most \(C/\rho_p\) on each nonzero mode by (3). The scaled series converges uniformly and the absolute third trace costs \(O(W)\) by the inverse-cube sum, with lowest-scale contribution at most \(C b^3\le C W\). Combining with (20), (22), and restoring the high tail yields (2), since the linear trace cancels and \(-\mathbb E_g\Theta=W\beta_N(a)\).

### 9. Reduced second coefficient

One can remove the second transport entirely from the coefficient:
\[
             \boxed{\displaystyle
                  W\delta_N(a)=-\mathbb E_g P_6+
                                            \tfrac12{\rm Var}_g\Theta .}         \tag{23}
\]
Write \(F_4=:\Theta_4:_g\). By (6) and Gaussian integration by parts,
\(\mathbb E_g\langle\nabla\Theta,K\rangle=\mathbb E_g(\Theta F_4)=\mathbb E_g F_4^2\).
A second identity is
\[
             \mathbb E_g F_4^2
                    =\mathbb E_g\left(\langle K,QK\rangle+{\rm Tr}(Z^2)\right).
\]
For this use \(\mathbb E_g F_4^2=\mathbb E_g\langle\nabla F_4,K\rangle\), differentiate (6), and integrate each term \(K_i(\partial_i K_j)(Qy)_j\) by parts in \(y_j\). The terms \(K_i\partial_j\partial_i K_j\) cancel the differentiated divergence and the remaining sum is \(\sum_{i,j}\partial_j K_i\partial_i K_j\). This verifies the ordinary trace of the square in (5). The centered quadratic term in (6) has variance \(\tfrac12{\rm Tr}((GM)^2)\), and the two Wick degrees are orthogonal. Substitution in (5) proves (23).

## Not done / not checked

GAP: The shell estimates, especially the projected product in (13), the high-to-low score comparison (8) and the determinant remainders in (18), require independent review. The proof presumes the stated chart, curvature and Gaussian inputs. The constants in \(\lesssim_*\) are not optimized. The vanishing error uses the powers in (1) and the even cutoff to eliminate the odd fifth-order scalar contribution.

GAP: Formula (23) is a finite-box coefficient at the fixed angular tuple. No comparison of \(\delta_N(a)\) across periods or tuples is proved. An \(O(1)\) difference between two such coefficients could still cost \(O(W/t^2)\). The local log integral is separate from a signed derivative, the angular integration and the Wilson coverage statement. No physical-scale seed or continuum mass gap is inferred.

## Resume here

Check the Hilbert–Schmidt estimate and the random operator estimate in (13) separately, then the uses of (16) and (17) in (22). For a comparison between periods or angular tuples, (23) uses only the original Gaussian precision and the first transport. Check every term of \(P_6\), including the sign of \(J_4\), against the fixed-box expansion.
