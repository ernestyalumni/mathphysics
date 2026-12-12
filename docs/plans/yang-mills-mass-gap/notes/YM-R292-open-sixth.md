# YM-R292 | A sixth-power scale for the heat endpoint

## Result

Let \(m=2r,\ n=2m=4r,\ V=n^3\) in the fundamental \(SU(2)\) Wilson theory. Write \(T_t\) for the positive projected step at coupling \(t\), \(H=-\sum_e\Delta_e\) for the free spatial link Hamiltonian on round unit spheres and
\[
      A_s=e^{-sH/2}T_t^r e^{-sH/2},\quad
      Z_j(s)={\rm Tr}\,A_s^j,\quad
      K(s)=2\log Z_2(s)-\log Z_4(s),\quad
      h=e^{-12s}.
\]
The quantitative scale in this note is
\[
       \ell=\lfloor t^{1/6}\rfloor,\qquad
       r\ge \ell\log(2+t),\qquad t\ \text{sufficiently large}.       \tag{1}
\]
In particular \(r\ge\ell^2\) suffices for large \(t\). There are absolute constants \(h_0>0,\ C<\infty\) such that
\[
       \boxed{\quad
       0\le K(s)\le C\frac{Vh}{t^2}\left(\ell^{-1}+t^2h^{1/4}\right)
                       \qquad (0<h\le h_0).
              \quad}                                                \tag{2}
\]
At \(t\asymp\log M,\ m=LM\), with fixed positive multiplier \(L\) and integral periods, this proves \(K(s)\to0\) throughout every window \(Vh/t^2\le a(t)\) with \(a(t)=o(t^{1/6})\). Indeed \(V h^{5/4}\le(t^2 a(t))^{5/4}V^{-1/4}\), which tends to zero. In particular every fixed exponent below \(1/6\) is available. The times in this assertion still tend to infinity. There is no bound here at \(h=1\).

The principal auxiliary estimate is uniform in the depth \(1\le k\le\ell\). Let \(j_0(t)\) be the normalized single-link kinetic integral, \(U_r(t)=\langle1,T_t^r1\rangle\), and \(\mathcal D\) the three-dimensional frequency integral in Section 1. With precisely the same \(\mathcal D\) and all \(\tau\in[t/2,t]\),
\[
 \begin{aligned}
      \frac1V\log\frac{U_r(t)}{j_0(t)^{3Vr}}
                  &\ge-r\mathcal D-Cr/\ell,\\
      \frac1V\log\frac{\|T_\tau^k1\|_\infty}{j_0(\tau)^{3Vk}}
                  &\le-k\mathcal D+C .
 \end{aligned}                                                       \tag{3}
\]
The bounded additive error in the second line holds even when \(k\) varies. It yields bounded scaled moments for each face through depth \(\ell\) by softening just its **own** layer, with a separate estimate on the preceding prefix.

## Labels

**conjectured**. Paper argument for independent review. Uses the Wilson convention and positive slab method of YM-R281, the open-pressure approach of YM-R285 and YM-R286, and the interpolation between direct and switched pairings of two heat joins. The determinant computations and finite projection estimates at this larger scale are given here. No measurements, formal replay or physical mass-gap claim.

## Evidence

### 1. Conventions and the long open lower bound

All Haar measures are probability measures. Write \(p_f=1-\operatorname{ReTr}(U_f)/2=|U_f-1|^2/2\) for a plaquette price. Let \(P(x_j)\) sum the magnetic prices of spatial slice \(x_j\), and \(E_j\) sum the electric prices between consecutive slices. Write
\[
           L_j=E_j+\tfrac12(P(x_j)+P(x_{j+1})),\qquad
           S_{0:k}=\sum_{j=0}^{k-1}L_j .
\]
The step \(T_t\) integrates \(e^{-tL_j}\) over its ordinary temporal links. With temporal links fixed at identity the electric kernels are positive semidefinite by the exponential tensor series. Integrating the temporal links projects by site rotations commuting with this product kernel. Conjugating by the magnetic half weights preserves positivity. The result is symmetric, smooth, strictly positive as a kernel, and separately invariant under site rotations at the two ends. No spatial center sector is removed.

For open arms, and also for arms with a fixed starting slice, one may first fix every temporal link and rotate successive spatial slices, keeping the first fixed and making the temporal links identity. The transformations preserve spatial Haar and there is no residual time seam on the open path. In these variables \(E_j=\sum_e|x_{j+1,e}-x_{j,e}|^2/2\). Thus
\[
       j_0(t)=\int e^{-t(1-\operatorname{Re}u)}\,du
              =c_0 t^{-3/2}(1+O(1/t)),\qquad
                  c_0=(2\pi)^{3/2}/(2\pi^2).
\]
For this expansion integrate \((2/\pi)e^{-t(1-\cos\theta)}\sin^2\theta\) on \([0,\pi]\). The fourth-order Taylor errors in \(1-\cos\theta\) and \(\sin^2\theta\) give the indicated relative error using \(1-\cos\theta\ge2\theta^2/\pi^2\) for the Gaussian majorant.

Define, with normalized Fourier measure,
\[
 \eta(\xi)=\sum_{i=1}^3|e^{i\xi_i}-1|^2,\qquad
 \omega(v)=2\operatorname{arsinh}(\sqrt v/2),\qquad
 \mathcal D=3\int_{[-\pi,\pi]^3}\omega(\eta(\xi))\,\frac{d^3\xi}{(2\pi)^3}.
                                                                    \tag{4}
\]
In particular \(2(\cosh\omega(v)-1)=v\), and \(\xi\mapsto\omega(\eta(\xi))\) is Lipschitz since \(\sqrt\eta\) is the norm of the Fourier difference vector and \(2\operatorname{arsinh}(x/2)\) has derivative at most one. The factor three in (4) counts the three colors, two transverse spatial polarizations, and the one-half in the Gaussian log determinant.

Use the stereographic coordinates
\[
        x=\Phi(z)=\left(\frac{1-|z|^2/4}{1+|z|^2/4},
                         \frac{z}{1+|z|^2/4}\right),\qquad
        z=a/\sqrt t .
\]
Their probability Haar element is
\((2\pi^2)^{-1} t^{-3/2}(1+|a|^2/(4t))^{-3}d^3 a\)
by the conformal metric factor \((1+|z|^2/4)^{-2}\), with the antipode a null set. We have \(|x-1|\le |z|\) and \(|x-1-(0,z)|\le C|z|^2\). In a product of up to four links or inverses the linear error is bounded by \(C(\sum |z_i|)^2\) by telescoping. The error in the scaled price \(t p_f\) against half the squared oriented sum of the \(a_i\) is at most \(C t^{-1/2}(\sum |a_i|)^3\).

For the lower estimate on \(U_r\) use a Gaussian trial on all \(9V(r+1)\) real spatial components with precision
\[
     K_\mu=D_{\rm time}^*D_{\rm time}
                 +d_{\rm sp}^*W d_{\rm sp}+\mu^2 I,\qquad
                 \mu=1/\ell .
\]
The first term takes temporal differences without wrap. The second uses the linear spatial curl, with weights one except at both open ends where they are \(1/2\). The variance of each component is bounded by \(C\ell\). Indeed on one temporal column, average the identity expressing \(a_j\) in terms of another value and the intervening differences over an interval of \(\ell\) sites containing \(j\). Cauchy–Schwarz gives
\[
         |a_j|^2\le(2/\ell)\sum |a_i|^2+2\ell\sum |a_{i+1}-a_i|^2 .
\]
The interval exists even at the endpoints by (1). The evaluation norm squared in the precision form is the corresponding inverse diagonal entry. Adding the nonnegative magnetic term can only lower this norm.

For a Gaussian trial with density \(g\) and unnormalized integrand \(f\) in these coordinates, \(\log\int f\ge\mathbb E_g(\log f-\log g)\). The expectation of the trial quadratic in the action is \(\tfrac12{\rm Tr}(I-\mu^2K_\mu^{-1})\), bounded by half the number of variables. Dropping this favorable mass subtraction gives
\[
 \log U_r(t)\ge
      3V(r+1)\log(c_0 t^{-3/2})
       -\tfrac12\log\det K_\mu
       -C V(r+1)\left(\ell^{3/2}/\sqrt t+\ell/t\right).               \tag{5}
\]
Here the third moments of the Gaussian variables bound the price errors above, and \(3\sum|a|^2/(4t)\) bounds the absolute Haar log correction. The Gaussian normalization and the constant part of the Haar density account for the first term including the extra open slice.

For an upper bound on \(\log\det K_\mu\) add the temporal wrap and the missing magnetic half weights. These additions are nonnegative forms. In spatial frequency the one-color curl square has eigenvalues \(0,\eta,\eta\), since it is \(\eta I-vv^*\) for the vector of spatial differences, up to Fourier convention. This list is valid also at zero frequency. With periodic time length \(d=r+1\), the determinant for one temporal column with added potential \(v>0\) equals
\[
           \prod_{j=0}^{d-1}\big(2\cosh\omega(v)-2\cos(2\pi j/d)\big)
                =4\sinh^2(d\omega(v)/2)\le e^{d\omega(v)} .
\]
Factor each term as \(e^\omega|1-e^{-\omega+2\pi i j/d}|^2\) and use the roots of unity. The longitudinal contribution has \(v=\mu^2\), hence \(\omega(v)\le\mu\). The transverse contributions have \(v=\eta+\mu^2\), giving \(\omega(v)\le\omega(\eta)+\mu\). Thus \((2Vr)^{-1}\log\det K_\mu\le\mathcal D+O(1/\ell+1/n+1/r)\) by the Lipschitz spatial Riemann sum. This argument counts every slow mode, including the spatial zero frequency and the longitudinal modes.

Subtract \(3Vr\log j_0(t)\) from (5). The extra slice costs \(O((\log t)/r)\) after division by \(Vr\), which is \(O(1/\ell)\) by (1). The other errors have that order or smaller because \(\ell^6\le t<(\ell+1)^6\). This proves the first inequality in (3).

### 2. Uniform pinned estimate. Spatial blocks and their initial gauge

Fix any \(k\in\{1,\ldots,\ell\}\), \(\tau\in[t/2,t]\), and starting slice \(y\). After temporal gauge and division by \(j_0(\tau)^{3Vk}\), the electric factors generate independent spatial link walks starting from \(y_e\), with right increments of density \(e^{-\tau(1-\operatorname{Re}u)}/j_0(\tau)\). The temporal endpoint magnetic weights are both one half. Partition each spatial circle into intervals of \(\ell\) to \(2\ell\) sites, by using \(\lfloor n/\ell\rfloor\) intervals and adding the remainder to one. Keep only magnetic plaquettes internal to the resulting rectangular blocks. Dropping other prices increases the integral. Link walks outside the internal edge sets integrate to one and the remaining bounds factor by blocks.

For one block let \(v\) be its number of sites, so \(\ell^3\le v\le8\ell^3\), and write \(P_B(y)\) for its internal starting magnetic price. We prove a block bound
\[
                  \log I_B(y)\le -vk\mathcal D+C v ,               \tag{6}
\]
where \(I_B\) is the normalized walk expectation of the exponential of minus \(\tau\) times the block magnetic action. For \(\tau P_B(y)>A v k\), the starting half weight bounds \(I_B\) by \(e^{-A v k/2}\), sufficient for fixed \(A>2\mathcal D\). Otherwise we choose a time-independent site gauge with
\[
                 \sum_{e\text{ internal}} |y_e-1|^2
                         \le C\ell^2 P_B(y)
                         \le C_A\ell^2 v k/\tau .                   \tag{7}
\]
Here \(y_e\) on the left denotes the transformed link. The choice will not involve the random walks.

For (7) take a uniformly random root \(b\) in the block and transport along paths in increasing coordinate order, starting at that root. In each direction move monotonically to the required coordinate, allowing either sign. The transformed positive edge \(e\) in direction \(i\), starting at \(x\), can be read by appending this edge to the path to \(x\), moving it back past the steps of directions \(j>i\), and comparing with the path to \(x+\widehat i\). If the \(i\) segment was negative, the appended step cancels its last step. At most \(C\ell\) swaps of perpendicular steps are needed. Each costs the distance of a face from identity by bi-invariance. Thus the squared distance is bounded by \(C\ell\) times the sum of the crossed prices. For each fixed \(ij\) face, \(i<j\), its expected number of uses is at most \(C\ell\). Indeed the starting coordinates below \(j\) must be the face's specified ones. The \(j\)-th starting coordinate has at most \(2\ell\) choices. Above \(j\) the starting coordinates are free, but every root coordinate there must take a specified value. The product of their choice counts cancels those root probabilities. Each \(j\) segment crosses that face at most once per starting position. Summing and taking a root achieving no more than the average proves (7). These rotations leave the walk increments independent, with unchanged central law. Equivalently \(T_\tau^k1(gy)=T_\tau^k1(y)\) by site invariance. In the swap count for direction \(j\), each coordinate below \(j\) is the target coordinate of the original path to \(x\), while the coordinates above \(j\) still equal their root values. This is the reason the cost is uniform in the starting links.

### 3. Uniform pinned estimate. Exceptional temporal columns

For each internal spatial edge call the sequence of its values over the \(k\) steps a column. Mark a column as exceptional if
\[
           \tau\sum_{j=0}^{k-1}|x_{j+1,e}-x_{j,e}|^2/2 > A'\ell .
\]
First fix \(A>2\mathcal D\). We will fix \(A'\) by the incidence constants below and only then take \(t\) sufficiently large depending on \(A,A'\). For a fixed \(A'\), independent of \(A\), the exceptional probability is at most
\[
         e^{-A'\ell/2}\big(j_0(\tau/2)/j_0(\tau)\big)^k
                    \le e^{-(A'/2-C)\ell}.
\]
These events are independent in the normalized electric reference. For a prescribed set \(S\) of exceptional columns, delete every magnetic face touching \(S\) at any time, including its starting and terminal occurrences. The deleted terms are nonnegative. Under the event of exactly this set the exceptional walks can now be integrated out for their probability cost. The remaining column integrals still carry the restriction that they are nonexceptional. In particular no electric factor on them has been dropped.

Write \(x_{j,e}=\Phi(a_{j,e}/\sqrt\tau)y_e\) on a remaining column. Its walk travels distance at most \(\sqrt{2k A'\ell/\tau}\) from the start, by summing the electric differences. Consequently the initial array is \(a_0=0\) and all the other coordinates satisfy \(|a_{j,e}|\le C_{A'}\ell\) for large \(\ell\). Indeed \(2A'\ell^2/\tau\le1\) eventually, and the inverse formula gives \(|z|\le2|\Phi(z)-1|\) at chord length at most one. This bound is about the given \(y_e\), with no pointwise smallness required of \(y_e-1\).

For each spatial face let \(Y_f=U_f(y)\). The first derivative in the left coordinates of the product \(U_f(x)Y_f^{-1}\) at \(x=y\) is a real linear map into the imaginary quaternion components, denoted by \((d_y a)_f\). Its coefficients are signed orthogonal rotations from multiplying the neighboring factors, including the derivative of the inverse for a reversed link. At identity it is the ordinary incidence \(d_{\rm sp}\). With \(b_f=\sqrt\tau\,{\rm Im}(1-Y_f^{-1})\), expand the scaled face displacement
\[
       \sqrt\tau\,(U_f(x)-1)Y_f^{-1}
         =\sqrt\tau(1-Y_f^{-1})+(0,(d_y a)_f)
                                        + O_{A'}(\ell^2/\sqrt\tau).
\]
This follows by telescoping around \(y\) with at most four unit factors. The electric displacement \(\sqrt\tau(x_{j+1,e}-x_{j,e})y_e^{-1}\) has leading imaginary part \(a_{j+1,e}-a_{j,e}\) and the same error bound. For lower bounds on prices we can take just the imaginary components, which eliminates the constant real part above.

Let \(D_{\rm pin}\) be the difference operator with the starting array fixed at zero, \(W_k\) the spatial face weights on times \(1,\ldots,k\) with the final weight \(1/2\). Restrict \(d_y\) to the surviving magnetic faces to obtain \(d_{y,S}\). In this section the notation includes a copy of that operator at each positive time, and \(b_S\) repeats the corresponding shifts. Using
\(|v+w|^2\ge(1-\varepsilon)|v|^2-\varepsilon^{-1}|w|^2\)
with \(\varepsilon=1/\ell\) gives the lower bound on the remaining scaled action
\[
  \tfrac{1-\varepsilon}{2}
       \left(\|D_{\rm pin}a\|^2+
                      \|W_k^{1/2}(d_{y,S}a+b_S)\|^2\right)
                    -C_{A'}v k\,\ell^5/\tau .                       \tag{8}
\]
The nonnegative remaining starting magnetic term can be dropped. The error is \(O_{A'}(v)\) for every \(k\le\ell\) since \(\tau\ge t/2\). No sign of a cubic Taylor term is assumed.

After extracting the flat density use the upper bound one on each extra stereographic Haar factor and enlarge the remaining integral to the whole linear space. The normalized Gaussian factors cost at most \(\exp(Cvk/\tau)\) by the estimate on \(j_0\), and the factor \(1-\varepsilon\) in the precision costs \(\exp(Cvk/\ell)\). Completing the square removes \(b_S\) for an upper bound since the shifted least-squares minimum is nonnegative. Define
\[
         K_y(S)=D_{\rm pin}^*D_{\rm pin}+d_{y,S}^*W_k d_{y,S}
\]
on **all** internal columns, inserting only the time difference on the exceptional ones. This padding has determinant one because the pinned difference is triangular with unit diagonal. Thus the contribution of this set to \(I_B\) is at most
\[
       \exp\big(C_{A'} v-(A'/2-C)\ell |S|\big)
                                          (\det K_y(S))^{-1/2}.     \tag{9}
\]
The constants inside the exceptional probability do not depend on \(A'\).

The determinant loss in (9) is at most exponential in \(k|S|\), uniformly even for soft temporal modes. Here is a general comparison. Put \(L_0=D_{\rm pin}^*D_{\rm pin}\) including colors and all columns. If \(K\ge L_0\) and \(0\le B\le C P_D\), with \(P_D\) the projection onto all times and colors of a set \(D\) of columns, then
\[
  \log\frac{\det(K+B)}{\det K}
      \le \log\det(I+C P_D L_0^{-1}P_D)
      \le C' k |D| .                                                \tag{10}
\]
The first bound follows by determinant monotonicity, \(\det(I+AB)=\det(I+BA)\), and inverse order after compression. For one time column and color the right determinant is \(\det(L_{\rm one}+CI)/\det L_{\rm one}\), where \(\det L_{\rm one}=1\) and \(\|L_{\rm one}\|\le4\). This proves the bound with all three colors counted. In the application \(B=K_y(\varnothing)-K_y(S)\) is a positive sum over deleted magnetic rows, supported on a bounded spatial neighborhood of \(S\) with at most \(C|S|\) columns. The operator norm is bounded by incidence degree and orthogonal coefficients, independently of \(A'\). Take \(D\) to include every column in a deleted magnetic row, including unaffected columns adjacent to the deleted ones. Padding gives \(K_y(S)\ge L_0\) on the entire column space. For \(|D|\le C_{\rm inc}|S|\) take \(A'/2>C+C'C_{\rm inc}/2+1\), with \(C\) as in (9) and \(C'\) as in (10), so that the determinant loss is absorbed with a remaining factor at most \(e^{-\ell |S|}\) in (9). Summing over \(S\) costs at most \((1+e^{-\ell})^{3v}\). We conclude
\[
                     \log I_B\le -\tfrac12\log\det K_y(\varnothing)+Cv .
                                                                    \tag{11}
\]

### 4. Uniform pinned estimate. The magnetic determinant

It remains to compare the full covariant matrix in (11) to its value at identity. Write \(d_\theta=(1-\theta)d_{\rm sp}+\theta d_y\) on the internal spatial edges, and \(\mathcal L_\theta=W_k^{1/2}d_\theta\) including time copies. Take \(K_\theta=L_0+\mathcal L_\theta^*\mathcal L_\theta\). For one spatial slice the squared Hilbert–Schmidt norm of \(d_y-d_{\rm sp}\) is at most \(C\sum_e|y_e-1|^2\). Indeed the signed rotations in a row are formed from at most four link factors, each face has bounded incidence, and replacing a factor by identity has linear distance cost. By (7),
\[
                 \|\dot{\mathcal L}_\theta\|_{\rm HS}^2
                             \le C\ell^2 v k^2/\tau .
\]
Each row is at one time. The time-\(j\) diagonal block of \(L_0^{-1}\) is \(jI\) by summing from the pinned start. Hence
\[
 \begin{aligned}
   \|\dot{\mathcal L}_\theta K_\theta^{-1/2}\|_{\rm HS}^2
      &\le {\rm Tr}(\dot{\mathcal L}_\theta L_0^{-1}
                              \dot{\mathcal L}_\theta^*)
                       \le k\|\dot{\mathcal L}_\theta\|_{\rm HS}^2,\\
    \|\mathcal L_\theta K_\theta^{-1/2}\|_{\rm HS}^2&\le C v k .
 \end{aligned}
\]
The last estimate uses the operator norm bound one. Differentiation of the log determinant and Cauchy–Schwarz give
\[
         |\partial_\theta\log\det K_\theta|
                     \le C v\ell k^2/\sqrt\tau\le C'v .             \tag{12}
\]
This comparison keeps the initial gauge estimate in squared average and uses an inverse **diagonal** bound for the pinned walk.

For identity links pad the missing spatial wrap columns with pinned time differences. Going to periodic spatial curls adds only wrap magnetic rows at the boundary. They are supported on \(O(\ell^2)\) spatial columns, so (10) gives a log determinant change \(O(k\ell^2)=O(v)\). In spatial Fourier variables one longitudinal eigenvalue of the spatial curl square is zero and two transverse ones are \(\eta\), independently for each color. For a single such eigenvalue \(b\ge0\) the pinned time determinant equals
\[
                    \det(L_{\rm one}+b W_k)=\cosh(k\omega(b)).
\]
Indeed for \(k=1\) it is \(1+b/2\). With the empty determinant one, expansion from the first row for \(k\ge2\) gives the recurrence \(d_k=(2+b)d_{k-1}-d_{k-2}\). The last magnetic half weight is responsible for the initial value. In particular the longitudinal determinant is exactly one, and the same applies to the other two polarizations at zero frequency. The log of a transverse determinant differs from \(k\omega(\eta)\) by at most \(\log2\). By the Lipschitz Riemann estimate for (4), including all three colors,
\[
           \frac1{2v}\log\det K_{\rm periodic\ space}
                    =k\mathcal D+O(1+k/\ell)=k\mathcal D+O(1).
\]
Combining with (11)–(12) proves (6). Summing over disjoint blocks totaling \(V\) sites gives the pinned line of (3). The argument did not assume that the period is divisible by \(\ell\) or that \(k\) is comparable to \(\ell\).

### 5. Pairing the arms and controlling every layer through depth \(\ell\)

For \(w\in(0,1)\) define \(B(w)\) as free link heat of time \(-\log w/12\) followed by the site projection, and \(B(0)\) as the constant kernel one. More explicitly, for a spatial edge \(e=(i,j)\) the factors in its site integral are
\[
                k_{-\log w/12}(x_e,g_i y_e g_j^{-1}),
\]
where \(k\) is the single-link sphere heat kernel. For \(h\) sufficiently small these link weights are in \([1/2,2]\) and their first spatial log derivatives are bounded by an absolute constant, by the convergent heat series. All site integrals below use independent spin fields for different heat couplings. All four arms and both joins have one common spatial torus of integral periods.

Take two paths of length \(r\) in each direction between two joins. At the first join put
\[
       W_p(x,y)=B(p)(x_1,y_1)B(p)(x_2,y_2)
                   B(h-p)(x_1,y_2)B(h-p)(x_2,y_1),\qquad 0\le p\le h,
\]
where \(x_1,x_2\) are incoming and \(y_1,y_2\) outgoing. At the other join put \(W_h\). Write
\[
       \mathcal Z(p)={\rm Tr}((R\otimes R)W_p(R\otimes R)W_h),\qquad
                 R=T_t^r ,
\]
and \(\mathbb E_p\) for expectation in this normalized field integral. Following the pairings gives \(\mathcal Z(h)=Z_2(s)^2\) and \(\mathcal Z(0)=Z_4(s)\). Thus
\[
                  K(s)=\int_0^h \mathbb E_p\partial_p\log W_p\,dp . \tag{13}
\]
For this formula integrate the spins of \(W_p\) in the mark. The expansion in Section 9 supplies the one-sided derivative bounds at the endpoints. The four arms have distinct ordinary endpoint variables even at \(p=0,h\), since \(h\) is small.

For any arm read inward from either end, the following two estimates hold in this field law.
\[
 \begin{aligned}
     \frac1{V\ell}\log\mathbb E_p e^{\gamma t S_{0:\ell}}
         &\le\tfrac92\log\frac1{1-\gamma}+C/\ell
                                      &&(0<\gamma\le1/2),\\
     \mathbb E_p e^{t p_f/8}&\le C
                    &&\text{for every face in the first }\ell\text{ steps}.
 \end{aligned}                                                       \tag{14}
\]
The upper law need not be translation invariant in ordinary time.

Removing the bounded number of heat joins in both numerator and denominator of an exponential moment costs at most \(e^{CV}\), since each site-integrated factor is between \(2^{-3V}\) and \(2^{3V}\). The remaining arms cancel. The nonnegative spectral measure at \(1\) gives \(U_{r-k}(t)\le U_r(t)^{1-k/r}\). It follows as in YM-R286 that the first moment generating function in (14) is at most
\[
            e^{CV}\|T_{(1-\gamma)t}^\ell1\|_\infty\,U_r(t)^{-\ell/r}.
\]
The two determinant terms in (3) cancel and the kinetic integrals give the displayed \(9/2\), proving the first inequality.

For the second inequality first soften **one layer** \(L_j\), \(0\le j<\ell\). Removing the joins gives the ratio with numerator \(\langle1,T_t^j T_{t/2} T_t^{r-j-1}1\rangle\). Move the left power to \(1\), bound that factor by \(\|T_t^j1\|_\infty\), and use the symmetric positive kernel of \(T_{t/2}\) to obtain \(\|T_{t/2}1\|_\infty U_{r-j-1}(t)\) in the remaining integral. Use \(U_{r-j-1}/U_r\le U_r^{-(j+1)/r}\). This gives
\[
    \mathbb E_p e^{t L_j/2}
        \le e^{CV}\,\|T_t^j1\|_\infty
                  j_0(t/2)^{3V}\,U_r(t)^{-(j+1)/r}
        \le e^{C'V}.                                                \tag{15}
\]
For the first inequality use \(\|T_{t/2}1\|_\infty\le j_0(t/2)^{3V}\) by dropping magnetic costs. For the second, the pinned bound of (3) at the actual length \(j\) and the open bound cancel the terms \(3j\log j_0(t)\) and \(-j\mathcal D\) per spatial site. The remainder per site is bounded since \(3\log(j_0(t/2)/j_0(t))\), \(\mathcal D\), and \((j+1)/\ell\) are bounded. For \(j=0\) the prefix contributes one. The upper bound on the total prefix action alone would allow a loss growing with \(j\).

Here is the spatial comparison used in (14) and below. For a set of selected ordinary steps, assign to a spatial cube one quarter of each magnetic price on its six faces at each end of each selected step, and one quarter of each electric price based on its twelve edges in those steps. Write \(M_c\) for the assignment and \(S\) for the total selected action, so \(\sum_c M_c=S\). For every set \(D\) of cubes and \(0\le\gamma\le1/2\),
\[
       \log\mathbb E_p \exp\left(\gamma t\sum_{c\in D} M_c\right)
               \le\frac{|D|}{V}\log\mathbb E_p e^{\gamma t S}.
                                                                    \tag{16}
\]
In a spatial slicing direction keep all the ordinary transverse links, including temporal links, in the plane state, and the site spins of all heat couplings. A heat interaction crossing the slab has the equivalent form
\(k_\tau(g_i,x_e g_j y_e^{-1})\).
It is a positive semidefinite kernel on the spins when the two crossing links are identity. Restoring the crossing links acts by the site rotations of the adjacent endpoints on the two sides of that spin. An endpoint participating in two couplings acts on both spins. Each kernel is invariant under simultaneous rotations of the two planes. The other crossing kernels are the positive exponential tensors with the remaining nonnegative Wilson coefficients. Integrating crossing links is therefore a commuting gauge projection. The internal factors from a cube in one slab have identical patterns on the two planes, including the electric faces based on transverse edges. All remaining internal interactions can be divided equally between the incident slabs. Thus each slab is positive semidefinite and Hilbert–Schmidt. Schatten Hölder in the chosen spatial direction bounds the product trace by the geometric mean of traces with each slab repeated. Repetitions in the three spatial directions fix the three cube indices successively, just as in YM-R281 (10), proving (16). This argument uses no fractional powers of an integrated heat kernel. YM-R303 (4) gives the full plane operator \(M_{b_j}\Pi D_j\Pi M_{b_j}\). Here the cube terms stay within their own slab and the other internal terms are split by halves. Nonnegative crossing coefficients would permit \(\gamma\le1\) in (16). The other estimates in (14) only require the smaller range.

For one selected step \(j\), one incident cube, and \(\gamma=1/2\), each of the relevant face prices is covered with coefficient at least \(1/4\). Apply (15)–(16) to obtain the second line of (14). The same proof works at the far end of the selected arm by reversing its links. Thus we have uniform bounds of every fixed order for \(\sqrt t|U_f-1|\) on every face used in the next sections.

### 6. The finite curl projection and a bound on its individual potentials

Take four patches, one at each incident ordinary endpoint of \(W_p\), with identical spatial position for their target face. Each patch has spatial sites \(\{0,\ldots,\ell-1\}^3\) and depths \(0,\ldots,\ell\) measured inward. Center the target face in the bottom spatial plane away from the lateral sides. Use the direct sum of these patch spaces. In each patch give magnetic faces weight \(1/2\) at both temporal ends and all other faces weight one. Write \(w_i\) for the weight of each scalar face and color index, and use \(\|\cdot\|_w\) for the weighted Euclidean norm. Let \(d_B\) be the full box curl. Its restriction \(d\) uses test links that are not tangent to any lateral side and not tangent to the top at depth \(\ell\). Take \(\ell\ge4\). Bottom tangential links are allowed except on lateral sides. The top magnetic half matches the price covered by the first \(\ell\) layers. The remaining ordinary half there cannot enter the variation since its tangential links are not tested. In particular every incident ordinary face of an allowed link is included with its actual weight. The allowed curls are zero on top magnetic faces.

Let \(\Pi\) project onto \({\rm ran}\,d\) in the weighted metric and set \(P=I-\Pi\). The dimension on a single patch is \(d_*=9\ell(\ell-1)(\ell-2)^2\). Indeed subtract the gradient of the negative sum of the remaining temporal entries up to the top on each vertical line. The potential vanishes at the top and along the spatial sides, so the new field is allowed and has zero temporal component. Its spatial entries are determined by their successive temporal differences down from zero at the top. Hence the curl is injective on these representatives. Count three colors, three spatial directions, \(\ell-1\) positions in the link direction, \(\ell-2\) positions in each other spatial direction, and \(\ell\) depths.

For each scalar coordinate vector \(\delta_i\) put \(h_i=\Pi(\delta_i/w_i)\). The required improvement over an arbitrary Hilbert norm right inverse is
\[
    d z_i=h_i,\qquad \|z_i\|_1\le C\ell,\qquad
    \|z_i\|_\infty\le C,\qquad
    \|h_i\|_1+\|P(\delta_i/w_i)\|_1\le C\log(2\ell).                 \tag{17}
\]
The norms with subscripts 1 and \(\infty\) are ordinary unweighted coordinate norms. We give the construction to account for the boundary conditions.

Reflect the spatial directions to periods \(2(\ell-1)\) each, and the time direction to period \(4\ell\). On cochains use the ordinary orientation action of a reflection, with a minus sign when the reflected axis belongs to the oriented cell. Cell locations move with the geometric reflection, so for example a temporal interval based at \(j\) reflects across zero to one based at \(-j-1\). In each spatial coordinate use the **negative** of the ordinary reflection in the plane at zero, which also fixes the plane at \(\ell-1\) on this torus. In time use the ordinary reflection at zero and the negative of the ordinary reflection at \(\ell\). The two time operations commute since their compositions differ by \(4\ell\), and their product is minus translation by \(2\ell\). Thus all these signed actions form a commuting group of order \(2^3\cdot4=32\). They commute with incidence in the corresponding adjacent degrees.

On links the fixed subspace consists of extensions of the allowed links. Tangential links fixed by any negative reflection must vanish on that facet. Links perpendicular to it occur in reflected pairs. The same rule for faces forces zero on faces tangent to lateral or top facets. The unrestricted bottom tangential faces have half the orbit size of a generic face because of the positive time reflection. More explicitly, an unoriented coordinate interval perpendicular to a plane never has its midpoint in that integer plane. For tangential coordinates the only possible nontrivial stabilizers in the chosen box are reflections at the endpoints of those coordinates. Hence a nonforced face has orbit size 32 except for the bottom tangential ones of orbit size 16. The full torus squared norm of an extended face field is therefore 32 times its weighted patch squared norm on this subspace. The top weights do not matter there since those tangential components vanish.

An allowed link field extends by the stated rules, and its curl extends its ordinary patch curl by commutation. Conversely any full-torus curl fixed by the signed actions is the curl of an invariant link field, by averaging a link preimage over the group. Thus the full-torus curl projection on invariant inputs restricts to the patch projection in the weighted metric. If an output index \(i\) is forced zero, \(h_i=0\) and take \(z_i=0\). Otherwise extend \(\delta_i/w_i\) by the indicated reflections to an input \(b_i\) supported on at most 32 entries of size at most two.

On the reflected torus let \(d_T\) denote the full link curl and \(\Lambda\) the scalar positive nearest-neighbor Laplacian on each face component. The curl projection is \(d_T d_T^*\Lambda^{-1}\), with the inverse set to zero at zero frequency. Indeed away from zero the incidence symbol is exterior multiplication by the vector of Fourier differences, and on two-forms its product with the adjoint divided by the squared frequency norm projects onto its image. At zero all curls vanish. In fact time antiperiodicity removes constants from the signed subspace. All operators in this construction commute with the signed actions in the appropriate degrees. Take \(z_i\) to be the restriction of \(d_T^*\Lambda^{-1} b_i\). Its curl is the stipulated \(h_i\).

It suffices to bound first and second differences of the Green kernel on this torus of comparable sides. Let \(p_u\) be the heat probability kernel of \(\Lambda\). For \(u>0\),
\[
      \|\nabla_j p_u\|_1\le C(1+u)^{-1/2},\qquad
      \|\nabla_k\nabla_j p_u\|_1\le C(1+u)^{-1}.
\]
For the first bound realize the walk before periodizing by independent forward and backward Poisson jumps of mean \(u\) per direction. Shifting one forward count shows that the difference of two translates of its law has \(L^1\) norm at most \(\mathbb E|N/u-1|\le u^{-1/2}\) for that count \(N\). Periodization contracts the norm, and two is also a bound. The second estimate follows by splitting the time in half and putting one difference on each convolution factor. Backward differences have the same bounds.

For \(u\ge\ell^2\), after changing absolute constants these estimates gain a factor \(e^{-c u/\ell^2}\). Indeed split the time again and convolve with the other half minus the uniform kernel, since a difference has zero total mass. The \(L^1\) norm of that centered heat kernel is bounded by the sum of its nonconstant Fourier multipliers, at most \(C e^{-c u/\ell^2}\) by comparison with \(\sum_{j\in\mathbb Z^4\setminus\{0\}} e^{-c u|j|^2/\ell^2}\). Integrating the two estimates in time gives \(C\ell\) and \(C\log(2\ell)\) in \(L^1\) for the corresponding Green differences. For the first-difference supremum the Fourier bound is
\[
       \frac C{|\mathbb T|}\sum_{k\ne0}
               \left(\sum_\mu|e^{ik_\mu}-1|^2\right)^{-1/2}\le C' ,
\]
where \(|\mathbb T|\) is the number of sites on the reflected torus. In centered integer frequencies this follows from summing \(C\ell/|j|\) over \(O(\ell)\) radial shells in four dimensions and dividing by a volume of order \(\ell^4\). Applying the bounds to the finitely many entries of \(b_i\) proves (17), also after restriction. This construction does not require a Green kernel bound for a growing family of different gauges.

### 7. Coordinate variations at the larger scale

Use an ordered monotone tree from the lower corner of each patch, with ordinary time indexed inward and time links inverted if necessary. Write \(g_v\) for the path transport to \(v\), \(\widehat U_e=g_vU_e g_w^{-1}\) for \(e=(v,w)\), and \(\widehat U_f=g_v U_f g_v^{-1}\) for a face based at \(v\). Put
\[
   X_f=\sqrt t\,{\rm Im}\widehat U_f,\qquad
   a_e=\sqrt t\,{\rm Im}\widehat U_e,\qquad
   G=\Pi X,\qquad U=P X .
\]
The \(U\) without link subscripts here is the residual field. For example take the tree in the order of increasing spatial coordinates followed by inward time. The estimates from this point through (24) only need \(\ell^3\le\sqrt t,\ r\ge\ell\) and the uniform moment inputs (14) with bounded heat derivatives. The stronger length in (1) paid for the extra open slice after (5). The estimates below are uniform in the varying join \(p\in[0,h]\) when \(h\le h_0\). All \(L^j\) bounds on random variables refer to the normalized field law of Section 5, for each fixed finite moment order \(j\ge2\).

The second line of (14) gives \(\|\widehat U_f-1\|_{L^j}\le C_j/\sqrt t\) and \(\|X_f\|_{L^j}\le C_j\) everywhere on the patches. Appending one link to the tree path to its tail and moving it back through the later coordinate segments crosses at most \(4\ell\) higher steps. Each swap inserts one conjugate of the corresponding oriented face or its inverse. After the swaps the ordered path to the head cancels, giving \(|\widehat U_e-1|\le\sum_{\text{swaps}}|\widehat U_f-1|\) by bi-invariance. Hence
\[
       \|\widehat U_e-1\|_{L^j}\le C_j\ell/\sqrt t,\qquad
       X=d_B a+\xi,\qquad
          \sup_i\|\xi_i\|_{L^j}\le C_j\ell^2/\sqrt t .              \tag{18}
\]
For the last assertion expand the four factors of a face. The first-order imaginary parts give the oriented incidence. All remaining products have two or more deviations, so the bound follows by Hölder using higher fixed moments and the deterministic link distance bound two.

Let \(\partial_i\) denote the transported variation with coefficients \(z_i\) from (17). More explicitly, for each allowed link \(e=(v,w)\) and a unit color basis element \(b\) take infinitesimal left multiplication by \(g_v^{-1}b g_v\), with the coefficient from \(z_i\). The tree path to \(v\) omits \(e\). Thus each column has zero divergence in product Haar. If \(\Omega\) is the full positive unnormalized weight, set \(\mathcal L_i=t^{-1/2}\partial_i\). With \(\varepsilon_\ell=\ell^2/\sqrt t\le1/\ell\), we use the following estimates for integration by parts.
\[
 \begin{aligned}
       -\mathcal L_i\log\Omega&=G_i+O_{L^j}(\varepsilon_\ell),\\
       \mathcal L_i G_k&=\langle h_i,h_k\rangle_w
                                              +O_{L^j}(\varepsilon_\ell),\\
       \mathcal L_i U_k&=O_{L^j}(\varepsilon_\ell).
 \end{aligned}                                                       \tag{19}
\]
Indices here are scalar face and color indices. The estimates are needed for **coordinate projections**, without a claim for arbitrary normalized directions.

For the first line the direct face derivative in a transported frame inserts the signed imaginary color on incidence, with \(L^j\) error \(C_j\ell/\sqrt t\) by (18). In the derivative of the chord price this is paired with the scaled face deviation, which has bounded higher moments by (14). Differentiating the face's conjugating transport does not change its price. There is bounded incidence per link, with exactly the weights of the allowed curl. An incident heat factor has bounded one-link log derivative before division by \(\sqrt t\). Summation with \(\|z_i\|_1\le C\ell\) gives the first line since \(\langle X,dz_i\rangle_w=\langle X,h_i\rangle_w=G_i\).

For the derivative of \(X\) itself, the direct error on each output component is \(O_{L^j}(\ell/\sqrt t)\) because only a bounded number of incident links enter and \(\|z_i\|_\infty\le C\). For a tree link varied by \(g_v^{-1}b g_v\), the transport to each descendant changes by \(g_u\mapsto e^{sb}g_u\), while paths not using that link stay fixed. A non-tree link changes no base frame. Thus the frame term for an affected face is a commutator \([b,\widehat U_f]=[b,\widehat U_f-1]\) before scaling, costing at most \(C_j/\sqrt t\) in \(L^j\) per unit input after removing the scale of \(X\). Its sum over the path is at most \(C_j\ell/\sqrt t\) by the \(L^1\) coordinate bound in (17). Therefore
\[
               \sup_k\|(\mathcal L_i X-h_i)_k\|_{L^j}
                                           \le C_j\ell/\sqrt t .
\]
Pair with \(h_k\) or \(P(\delta_k/w_k)\). Their ordinary coordinate sums are \(O(\log(2\ell))\), and the main term vanishes in the second pairing. This proves (19). There is no derivative through the links of a different patch. The density couples the patches through heat factors but the endpoint variables are distinct.

For each even moment order \(j\), integrate by parts with \(G_i^{j-1}\). If \(M=\|G_i\|_{L^j}\), (19) and \(\|h_i\|_w^2\le 2\) give
\[
        M^j\le(j-1)(2+C_j\varepsilon_\ell)M^{j-2}
                                 +C_j\varepsilon_\ell M^{j-1}.
\]
This bounds every fixed moment of \(G_i\) and hence of \(U_i=X_i-G_i\). Taking linear and cubic products in the same integration by parts gives
\[
 \begin{aligned}
      \mathbb E_p G_iG_j &= b_{ij}+O(\varepsilon_\ell),\\
      \mathbb E_p G_iG_jG_kG_l
          &=b_{ij}b_{kl}+b_{ik}b_{jl}+b_{il}b_{jk}+O(\varepsilon_\ell),
                \qquad b_{ij}=\langle h_i,h_j\rangle_w .
 \end{aligned}                                                       \tag{20}
\]
All error products are controlled by Hölder and the just-established moment bounds. These identities allow repeated indices.

### 8. Fourth moments at the endpoint and cancellation of the two projections

On any single patch, the matrix \((\sqrt{w_i w_j}\,b_{ij})\) is an orthogonal projection in ordinary coordinates, since its entries are the matrix elements of \(\Pi\) in the weighted orthonormal coordinate basis. Its trace and squared Hilbert–Schmidt norm are both \(d_*\). Summing the coordinate estimates (20) with the weights therefore gives
\[
 \begin{aligned}
      \mathbb E_p\|G\|_w^2&=d_*+O(\ell^4\varepsilon_\ell),\\
      \mathbb E_p(\|G\|_w^2-d_*)^2
                         &\le C(\ell^4+\ell^8\varepsilon_\ell)
                          \le C\ell^7 .
 \end{aligned}                                                       \tag{21}
\]
Indeed the leading second moment of the squared norm is \(d_*^2+2d_*\). This uses only the coordinate tests of Section 7, including the entries forced zero by the boundary.

For the full field use all spatial cubes meeting any spatial patch face or edge, at most \((\ell+1)^3\) cubes. Their assignments for the first \(\ell\) steps cover the patch action, so \(\|X\|_w^2\le2t\sum_{c\in D}M_c\) by \(|X_f|^2\le2t p_f\). From (14) and (16), for \(0<\gamma\le1/2\),
\[
           \log\mathbb E_p e^{\gamma(\|X\|_w^2-d_*)/2}
                             \le C\ell^4(\gamma^2+1/\ell).
\]
Here \(9|D|\ell-d_*\le C\ell^3\), and \(\log(1/(1-\gamma))-\gamma\le C\gamma^2\). Set \(\gamma=\ell^{-1/2}\). For \(x\ge C'\ell^{-1/2}\) and \(C'\) large, the probability of \(\|X\|_w^2-d_*\ge x\ell^4\) is at most \(\exp(-x\ell^{7/2}/4)\). Integrating against \(2x\,dx\) bounds \(\mathbb E_p[(\|X\|_w^2-d_*)_+^2]\) by \(C\ell^7\). Since
\(\|U\|_w^2=\|X\|_w^2-\|G\|_w^2\), (21) gives
\[
                            \mathbb E_p\|U\|_w^4\le C\ell^7 .         \tag{22}
\]

For the central bottom coordinate write \(U=v+P\xi,\ v=P d_B a\). The field \(v\) is a difference of exact curls in the box. It is closed and orthogonal to every allowed curl. Reflecting it across the bottom plane, evenly for spatial faces and oddly for temporal faces, gives a closed and coclosed field near the central bottom face. Every cube lies on one side, and the ordinary adjoint test is twice the weighted pairing with the symmetrized link test. The fixed magnetic plane then has just the correct weight. The two exterior Laplacian terms on faces add to the scalar nearest-neighbor Laplacian componentwise. Thus these components are harmonic at distances a fixed fraction of \(\ell\) from the sides and top and its reflection.

The interior estimate of YM-R286 (18) gives \(|v_i|\le C\ell^{-2}\|v\|_w\) at the target. For completeness, the identity
\[
     (u_x-u_y)(\chi_x^2u_x-\chi_y^2u_y)
       =(\chi_xu_x-\chi_yu_y)^2-u_xu_y(\chi_x-\chi_y)^2
\]
in the summed harmonic equation bounds the first differences in a smaller box by \(C\ell^{-1}\|u\|_2\) using a cutoff of slope \(C/\ell\). Iterate on nested boxes through order three for harmonic differences. A smooth cutoff sampled at scale \(\ell\) and supported in the inner region then has
\(\int(1+\ell^2\omega_0)^3|\widehat{\chi u}|^2\le C\|u\|_2^2\)
by the product rule and Parseval, where \(\omega_0(k)=\sum_{\mu=0}^3 |e^{ik_\mu}-1|^2\). Its inverse weight integrates to \(O(\ell^{-4})\) in four dimensions. Fourier inversion and Cauchy–Schwarz give the estimate with the cutoff one at the center. The reflected norm needed here is bounded by the weighted box norm up to an absolute factor.

By (18), \(\big\|\|\xi\|_w\big\|_{L^4}\le C\ell^2\varepsilon_\ell\). Together with (22) this gives \(\big\|\|v\|_w\big\|_{L^4}\le C\ell^{7/4}\). The point correction follows from (17) applied once more.
\[
             \|(P\xi)_i\|_{L^4}\le C\log(2\ell)\varepsilon_\ell
                                            \le C'\ell^{-1/4}.
\]
Using only the full box norm for this point correction would lose the asserted bound at the larger scale. Hence at each central bottom face \(f\),
\[
                              \mathbb E_p |U_f|^4\le C/\ell .        \tag{23}
\]

Now consider the four copies of a single matched face at \(W_p\). For a scalar index \(i\) in one patch and a quadratic product \(Z\) of \(X,G,U\) at the chosen face of another patch, \(\mathcal L_i Z=0\). Applying (19) to the tests \(G_i Z\) and \(U_i Z\) gives
\[
        \mathbb E_p G_i^2 Z=b_{ii}\mathbb E_p Z+O(\varepsilon_\ell),
                        \qquad
        \mathbb E_p G_i U_i Z=O(\varepsilon_\ell) .
\]
The latter bound uses the residual derivative in (19). Thus replacing \(|X_f|^2\) by \(|U_f|^2\) inside this expectation contributes the deterministic multiple \(\sum_{i\text{ at }f} b_{ii}\) of \(\mathbb E_p Z\), up to \(O(\varepsilon_\ell)\). This multiple is identical for the four patches by their geometry. Subtract first on the two incoming copies, then on the two outgoing copies, so that both constants cancel. Consequently
\[
 \begin{aligned}
  &\mathbb E_p[(|X_{x_1}|^2-|X_{x_2}|^2)(|X_{y_1}|^2-|X_{y_2}|^2)]\\
  &\hspace{6mm}=
   \mathbb E_p[(|U_{x_1}|^2-|U_{x_2}|^2)(|U_{y_1}|^2-|U_{y_2}|^2)]
                                                + O(\varepsilon_\ell)
        =O(1/\ell),
 \end{aligned}
\]
where each subscript now identifies the matched magnetic face in that field. The last bound uses (23) and Cauchy–Schwarz. Finally \(p_f=1-\chi_f/2\) with \(\chi_f={\rm Tr}\,U_f\), and \(|{\rm Im}\,U_f|^2=2p_f-p_f^2\). Thus \(2t p_f=|X_f|^2+t p_f^2\), with \(\|t p_f^2\|_{L^2}\le C/t\) by (14). This error is absorbed since \(\ell\le t\). We have proved the per-face signed estimate
\[
   \left|\mathbb E_p[(p_f(x_1)-p_f(x_2))(p_f(y_1)-p_f(y_2))]\right|
                                      \le C/(t^2\ell).              \tag{24}
\]
The spatial support of the auxiliary projection grows with \(\ell\), but the statement in (24) is for one plaquette on each copy. Homogeneity allows the four patches to be centered at any selected spatial face.

### 9. Completion of the trace estimate

Here are the precise small-intensity inputs for (13). For an absolute \(h_0>0\) chosen sufficiently small, we have uniformly in the endpoint fields and \(0<w\le h_0\)
\[
         \partial_w\log B(w)(x,y)
              =\sum_f \chi_f(x)\chi_f(y)+O(Vw^{1/4}),\qquad
               \chi_f(x)={\rm Tr}\,U_f(x).                          \tag{25}
\]
To verify the differentiated bound put \(z=w^{1/12}\). The single-link heat series has coefficients \(z^{l(l+2)}\) multiplying the spherical projection kernels, bounded in absolute value by \((l+1)^2\) by their constant diagonal and Cauchy–Schwarz. Its nonconstant part is bounded by \(C_0 |z|^3\) for complex \(|z|\le1/2\).

As in YM-R281 Section 3, expand the site-averaged product by selected nonconstant edges. A leaf vanishes by integration of its spin. Remaining components are vertex-disjoint, each of size \(j\ge4\), with at most \(j\) vertices and weight of modulus at most \((C_0|z|^3)^j\). At most \(6^{2j}\) connected \(j\)-edge sets contain a fixed vertex by doubling edges and tracing a closed walk. In any vertex subset separate families by the component at a chosen vertex. Inductively the partition ratio upon deleting that vertex, taken as original over deleted, lies within \(1/2\) of one for \(72 C_0|z|^3\le1/2\). Indeed the new component deletes at most \(j-1\) other vertices at cost at most \(2^{j-1}\) by the previous deletion bounds, and \(\sum_{j\ge4}(72 C_0|z|^3)^j\le1/8\). This proves an analytic log bounded by \(CV\) on an absolute disk about zero by summing the deletion logarithms.

The first nonconstant degree is twelve. A permitted support there must be an elementary square with degree-one harmonics on all four edges. The tensor projection onto those harmonics followed by site averaging projects onto a one-dimensional invariant space on the square. In a tree gauge its functions are conjugation-invariant linear coordinates of the remaining chord. The spanning vector \(\chi_f\) has norm one by the Haar distribution of that holonomy. Hence the coefficient of \(z^{12}\) is the sum of the displayed products in (25). There are no degrees thirteen or fourteen, since a new edge requires at least three powers and replacing the lowest harmonic on an edge costs at least five extra powers. These statements also hold for the log. Cauchy bounds on its coefficients in the fixed disk give \(O(V z^{14})\) for the derivative of the remainder in the smaller half disk. Division by \(12z^{11}\) proves (25), including existence of the one-sided derivative at zero. Choose \(h_0\) to ensure this range and the heat bounds of Section 5.

Applying (25) to the two direct and two switched factors cancels the constant and the separate terms, giving
\[
     \partial_p\log W_p
       =4\sum_f(p_f(x_1)-p_f(x_2))(p_f(y_1)-p_f(y_2))+O(Vh^{1/4}).
\]
There are \(3V\) faces. Use (24), integrate (13) over length \(h\), and use \(Z_4(s)\le Z_2(s)^2\) to obtain (2).

## Not done / not checked

GAP: The missing fixed-time estimate is much stronger than any fixed inverse power of \(t\) at a spatial volume exponential in \(t\). Even the \(O(Vh^{5/4})\) term above was bounded without a connected cancellation and is not controlled at a fixed \(h\). There is no removal of the remaining heat layers or physical mass-gap conclusion here.

## Resume here

Audit the pinned determinant comparison (7)–(12) for arbitrary \(1\le k\le\ell\), then the single softened layer (15), and separately the signed reflection and inverse column estimates (17). For further progress a bound on differences of the two distant pairing laws would be more relevant than another change of a logarithmic power at the late endpoint.
