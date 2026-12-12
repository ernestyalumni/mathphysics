# YM-R293 | A static price for one spatial observation

## Result

Use the ordinary fundamental \(SU(2)\) Wilson ring of YM-R287, with measure \(\mu\), spatial sides \(2m\), even time period \(m\ge4\), and coupling \(t>0\). Observe the spatial field at Euclidean time zero modulo site gauges, with law \(\rho\). Use the full nonnegative gradient generator \(\mathcal L\) in the original link metrics and the invariant sector even under reflection about zero. Write \(J\) for the isometry lifting a function of the observation, \(J^*\) for conditional expectation and
\[
              K_s=J^*e^{-s\mathcal L}J .
\]
For the stationary heat let \(I_{\rm slice}(s)\) be the mutual information between the same observation at stochastic times zero and \(s\). Let \(H_{\rm slice}(s)\) be the integral against \(\rho\) of the log diagonal of \(K_s\) using the kernel relative to \(\rho\).

The new inputs are two **static** quantities on centered spaces. For \(u\) on the slice minimize the full-field energy with conditional expectation \(u\), calling the minimizer \(F_u\) and the minimum \(Q(u)\). Count its energies in the mass \(\|F_u\|^2\), using the variational counting function \(N_{\mathcal A}\) of Section 1. The second input \(B(\Lambda)\) measures how strongly the omitted part of that minimizer couples to low energies of the conditional-mean-zero form. Its definition in (2) uses no stochastic trajectory or full heat spectrum. We obtain
\[
 \boxed{\quad
 \operatorname{Tr}_0(J^*{\bf1}_{\mathcal L\le\Lambda}J)
      \le \tfrac92 N_{\mathcal A}(8\Lambda)+\tfrac14 B(\Lambda) .
 \quad}                                                             \tag{1}
\]
The subscript zero excludes the constants. Section 3 gives an explicit sufficient criterion in terms of the ordinary spatial marginal spectrum and the two static comparisons. The resulting bound applies to \(H_{\rm slice}(2s)\) as well as \(I_{\rm slice}(s)\).

The massive periodic scalar lattice satisfies (5) at \(M=m/L\ge1\). It meets (6) there for \(L\ge10\). These are sufficient ranges. At mass \(L/m\), \(s=m^2/t\), the direct Gaussian calculation also gives
\[
 I_{\rm slice}(s)\asymp \frac{e^{-2L^2}}{(1+\min(m,L))^2}
                    \quad(L\ge1),\qquad
 I_{\rm slice}(s)=\log(1/L)+O(1)\quad (L\downarrow0),
\]
uniformly in the even period \(m\). A bound \(C L^3 e^{-cL^2}\) is therefore possible for \(L\ge1\) and impossible on the entire positive mass range.

Two controls delimit the assumptions. A periodic circle chain has the same observed marginal as independent spins but a nearly conserved observed bit. A separate elliptic Gaussian example shows why control of the minimizing extension spectrum alone can miss many small projections.

## Labels

**conjectured**. Paper calculation using the endpoint minimization idea of YM-R205 and the heat conventions of YM-R271 and YM-R287. The estimate uses the conditional-mean-zero spectrum through its coupling to the observed coordinates. No numerical measurements or formal replay.

## Evidence

### 1. A form on the observation and a prediction cost

Work on centered spaces, with real inner products for simplicity. Decompose a full function uniquely as \(Ju+v\), \(J^*v=0\). Write \(A\) for the nonnegative operator of the ordinary spatial marginal energy \(a(u)=\mathcal E(Ju)\), with \(\mathcal E(F)=\int |dF|^2d\mu\). This marginal can be computed before quotienting, using invariant spatial functions. Let \(D\) be the operator of the restriction of \(\mathcal E\) to \(\ker J^*\). It charges derivatives on **every** link of those functions, including the observed coordinates. It is different from keeping the slice fixed and running the heat on the remaining links.

Define \(T\) in this note by
\[
          \langle D^{1/2}Tu,D^{1/2}w\rangle=\mathcal E(Ju,w)
                         \qquad(J^*w=0),
\]
where the right side uses the polarized form. Then
\[
 F_u=Ju-Tu,\quad Q(u)=a(u)-\|D^{1/2}Tu\|^2,\qquad
 \mathcal E(Ju+v)=Q(u)+\|D^{1/2}(v+Tu)\|^2 .
\]
Thus \(N_{\mathcal A}(\lambda)\) is the largest dimension of a subspace on which \(Q(u)\le\lambda(\|u\|^2+\|Tu\|^2)\) for every vector. The normalization by the squared norm of the **full minimizer** matters. In operator expressions \(Q\) denotes the operator of \(Q(u)\) in the original spatial norm.

Write \(P_\ell={\bf1}_{D\le2\Lambda}\), \(P_h=I-P_\ell\), \(T_\ell=P_\ell T,\ T_h=P_hT\). Define
\[
 R_\Lambda=2 D^{1/2}T_\ell Q^{-1}T_\ell^*D^{1/2},\qquad
         B(\Lambda)=\operatorname{Tr}\big[R_\Lambda(I+R_\Lambda)^{-1}\big].
                                                                     \tag{2}
\]
Use the first operator only on the range of \(P_\ell\). Equivalently (2) sums \(\sigma^2/(1+\sigma^2)\) over the singular values of \(\sqrt2 D^{1/2}T_\ell Q^{-1/2}\). Even a very large low subspace of \(D\) contributes nothing in directions orthogonal to this image. One can use its image rank for a less precise sufficient estimate.

Here are domain details for Wilson. The full product is compact connected, with smooth positive density. At fixed finite size the usual gradient form has compact form embedding and a positive centered gap by comparison to product Haar. The symmetry projection commutes with the heat. Conditional expectation on the raw observed coordinates preserves the form domain, by differentiating under the smooth conditional probability and using its bounded log derivative. On the invariant space this is already the conditional expectation on the orbit. Reflection fixes the observed slice. Thus the decomposition preserves the form domain, the zero-mean conditional restriction is closed and densely defined in \(\ker J^*\), and the minimizer exists by the centered gap. The test for \(Tu\) can be written entirely in terms of a conditional score. In raw spatial coordinates \(x\) and other variables \(z\), let \(c(x,z)\) be the spatial gradient of the log density of \(\mu(dz\mid x)\) relative to product Haar. Then
\[
             \mathcal E(Ju,w)=-\int w\, c\cdot d_xu\,d\mu
                            \qquad(J^*w=0).
\]
Indeed differentiate the zero conditional mean. Integration by parts in \(x\) gives the same expression as
\[
 \int u\,\big[c\cdot d_x w+w\,({\rm div}_x c+c\cdot d_x\log\rho+|c|^2)\big]\,d\mu ,
\]
using the density of the marginal for \(\rho\) inside this formula. This bounds the pairing by \(C\|u\|\mathcal E(w)^{1/2}\) at fixed size using the centered gap. Approximation follows by smoothing and subtracting the conditional mean. Hence \(D^{1/2}T\) is bounded at fixed size, and \(Q\) is a bounded form perturbation of \(a\), with compact form embedding and positive centered gap. The full-minimizer mass is equivalent to the original norm there. None of these fixed-size boundedness constants enters (1).

### 2. Proof of the static count

Let \(F_j=Ju_j+v_j\) be an orthonormal list of all centered full eigenvectors of energies \(0<\lambda_j\le\Lambda\). Put \(v_{j,h}=P_h v_j\) and use the analogous low notation. Testing in the hidden space and then against \(F_{u_j}\) gives
\[
      D(v_j+Tu_j)=\lambda_j v_j,\qquad
        Q(u_j)=\lambda_j(\|u_j\|^2-\langle Tu_j,v_j\rangle).
\]
The first relation is initially weak and puts \(v_j+Tu_j\) in the operator domain of \(D\). On the high part \(v_{j,h}=-(I-\lambda_jD_h^{-1})^{-1}T_hu_j\), where \(D_h\) in this section only denotes the restriction of \(D\) to its high space. The inverse factor has norm at most two. On the low part use the first relation again. With \(Y_j=D^{1/2}v_{j,\ell}\),
\[
 Q(u_j)\le \Lambda(\|u_j\|^2+2\|T_hu_j\|^2)
           -\|D^{1/2}T_\ell u_j\|^2-\langle D^{1/2}T_\ell u_j,Y_j\rangle .
\]
Subtract \(Q(u_j)/2\) on both sides. For \(S=\sqrt2D^{1/2}T_\ell Q^{-1/2}\), \(x=Q^{1/2}u_j/\sqrt2\), the last three terms of the right side become
\[
   -\|Sx\|^2-\langle Sx,Y_j\rangle-\|x\|^2
           \le\tfrac14\langle Y_j,R_\Lambda(I+R_\Lambda)^{-1}Y_j\rangle
\]
by completing the square. Since \(\sum_j |v_{j,\ell}\rangle\langle v_{j,\ell}|\preceq P_\ell\) and \(D\le2\Lambda\) there, summation gives
\[
       \tfrac12\sum_j Q(u_j)\le2\Lambda W+\tfrac{\Lambda}2 B(\Lambda),
                  \qquad W=\sum_j(\|u_j\|^2+\|T_hu_j\|^2).          \tag{3}
\]

For the lower estimate use the intermediate mass \(\|u\|_h^2=\|u\|^2+\|T_hu\|^2\). The family \(u_j\) has squared synthesis norm at most \(9/4\) in this mass. Indeed
\[
              (u_j,T_hu_j)=(u_j,-v_{j,h})+
                                     (0,\lambda_j D_h^{-1}v_{j,h}) .
\]
The first family is a contraction on coefficient vectors by orthonormality of the original list. The second has norm at most \(\Lambda/(2\Lambda)=1/2\) by first multiplying the coefficients by \(\lambda_j\). Explicitly for scalar coefficients \(b_j\),
\[
 \left\|\sum_j b_j\lambda_j D_h^{-1}v_{j,h}\right\|
       \le (2\Lambda)^{-1}\Big(\sum_j\lambda_j^2 |b_j|^2\Big)^{1/2}
       \le\|b\|_2/2 .
\]
No uniform estimate on \(\|T\|\) is used.

The number of energies at most \(8\Lambda\) for \(Q\) in the intermediate mass is at most \(N_{\mathcal A}(8\Lambda)\) by the larger denominator in the latter. Project the family onto this low space in the intermediate mass. The sum of the projected squares is at most \((9/4)N_{\mathcal A}(8\Lambda)\) by the synthesis estimate. Therefore
\[
          \sum_j Q(u_j)\ge8\Lambda[W-(9/4)N_{\mathcal A}(8\Lambda)] .
\]
Combining with (3) and using \(\sum_j\|u_j\|^2\le W\) proves (1).

### 3. A sufficient marginal test at physical running

Conditional Jensen on each observed heat row gives
\[
 I_{\rm slice}(s)\le H_{\rm slice}(2s)
                 \le\log(1+\operatorname{Tr}_0 K_{2s}).
\]
In detail the squared integral of the compressed transition density on a row is at most the squared norm of the heat density at time \(s\) conditional on the initial observation and evaluated on the full final field. By reversibility and the semigroup property the latter is the compressed diagonal at \(2s\). Take logs after bounding the row entropy, then average, then apply Jensen. All constants are restored only in the displayed \(1+\) term. In particular this uses no semigroup identity for \(K_s\) itself. In the discrete full spectrum at fixed size, \(\operatorname{Tr}_0 K_{2s}=\int_0^\infty 2s e^{-2s\Lambda}\operatorname{Tr}_0(J^*{\bf1}_{\mathcal L\le\Lambda}J)\,d\Lambda\) by integrating each eigenvalue cutoff. Thus (1) gives
\[
 \operatorname{Tr}_0 K_{2s}
      \le \tfrac92\operatorname{Tr}_0 e^{-s\mathcal A/4}
         +\tfrac14\int_0^\infty 2s e^{-2s\Lambda}B(\Lambda)\,d\Lambda .           \tag{4}
\]
The first trace uses the full-minimizer mass. Each term is nonnegative so the integration is valid without an assumed bound.

Here is one concrete scalar criterion. At \(m=LM\), let \(N_A\) count the centered ordinary spatial marginal energies. Suppose for one constant \(C\ge1\) at the box under test
\[
   N_{\mathcal A}(\Lambda)\le N_A(CM\Lambda),\qquad
              B(\Lambda)\le C N_A(CM\Lambda)
                                  \qquad(\Lambda>0).               \tag{5}
\]
Then it suffices for \(I_{\rm slice}(m^2/t)\le1/20\) that
\[
       (9/2+C/4)\operatorname{Tr}_0
               \exp[-m^2 A/(4CMt)] \le e^{1/20}-1 .               \tag{6}
\]
This follows from (4), using the smaller heat parameter of the two bounds. Alternatively test the sum in (4) directly. The first comparison of (5) is an energy estimate for the solutions with a prescribed spatial prediction. The second only charges the part of the conditional force that reaches low energies in the zero-conditional-mean form. Both retain the actual conditional law. Adding independent unobserved variables with an arbitrary positive elliptic gradient generator does not change the estimate. The minimizer stays independent of those variables by averaging, and the subspace constant in them is reducing for \(D\), containing the range used in (2).

With the half-period pressure estimate of YM-R287 (1), (5)–(6) on the same even boxes \(m\ge128\) imply its finite hit. At physical running \(t\sim a_0\log M\) these hypotheses must hold together at a fixed selected \(L\) on arbitrarily fine qualifying meshes. A choice of \(C\) uniform over the desired meshes is useful. No such uniform input is inferred from compactness.

### 4. Calibration on the full massive lattice

Use real scalar variables with precision \(t(\Delta+\mu_0^2 I)\) and ordinary Euclidean heat energy. Here \(\Delta\) is the positive nearest-neighbor lattice Laplacian on the periodic time circle of length \(m\) and the three spatial circles of lengths \(2m\), and \(\mu_0=L/m>0\). The observed field is the spatial slice at zero, with no gauge quotient. Write in a real spatial Fourier basis, using the multiplicity list indexed by \(k\in\{-m,\ldots,m-1\}^3\),
\[
  \rho_k=\mu_0^2+4\sum_{i=1}^3\sin^2(\pi k_i/(2m)),\quad
  \nu_j=4\sin^2(\pi j/m),\quad
  h_k=\left(\frac1m\sum_{j=0}^{m-1}\frac1{\rho_k+\nu_j}\right)^{-1}.
\]
The notation \(\rho_k\) here denotes a Fourier price. Writing \(\cosh\omega_k=1+\rho_k/2\) gives
\[
                  h_k=\sqrt{\rho_k(4+\rho_k)}\tanh(m\omega_k/2).
\]
For example the inverse of the temporal precision without \(t\) on the infinite line has entries \(e^{-|i-j|\omega_k}/(2\sinh\omega_k)\) by the difference equation. Periodize that absolutely convergent kernel and take the diagonal.

In the product Hermite decomposition of the full Gaussian, group the states by the total degree \(\alpha_k\) in the temporal modes of each spatial \(k\). At fixed finite volume these are finite-dimensional mutually orthogonal reducing spaces for the full generator. In each space the energy is bounded below by
\[
                       g_\alpha=t\sum_k\alpha_k\rho_k .
\]
Indeed the energy eigenvalues are sums of \(t(\rho_k+\nu_j)\) with the respective occupation numbers. This follows by diagonalization of the Gaussian precision and the univariate Hermite formula. The observed subspace has exactly one direction in this group, the product of the standardized spatial Hermites of degrees \(\alpha_k\). Each spatial coordinate at time zero is a normalized linear combination of independent temporal Gaussians in its own spatial mode, so its Hermite polynomial of degree \(a\) is homogeneous in total Hermite degree \(a\), by the exponential generating function. Consequently the projections, \(D\), and the extension split over the same spaces. The preceding form calculation applies group by group and then by summation, requiring no compact-field estimates on the Gaussian conditional scores. If the reflection-even sector is used, the visible directions are already in that sector.

The ordinary marginal energy in this direction is \(t\sum_k\alpha_k h_k\). The Rayleigh quotient in the full-minimizer mass is at least \(g_\alpha\). The range contributing to (2) has dimension at most one per group, and is zero for \(g_\alpha>2\Lambda\). Hence with \(N_g\) the centered count of \(g_\alpha\),
\[
            N_{\mathcal A}(\Lambda)\le N_g(\Lambda),\qquad
                         B(\Lambda)\le N_g(2\Lambda).               \tag{7}
\]
In particular, at \(\mu_0=1/M\), \(M\ge1\),
\[
        \frac{\rho_k}{h_k}\ge
           \frac{\sqrt{\rho_k}}{\sqrt{4+\rho_k}}
           \ge \frac1{\sqrt5 M}.
\]
This proves (5) with \(C=2\sqrt5\), independently of \(L,M\). Also (6) holds eventually as \(L\) increases, uniformly in \(M\). Indeed \(m\omega_k\) is bounded away from zero for \(L\ge1\), using \(\omega_k=2\operatorname{arsinh}(\sqrt{\rho_k}/2)\) and \(M\ge1\). Thus \(m^2 h_k/(4CM)\ge c L\sqrt{L^2+4|k|^2}\) for a numerical \(c>0\). The centered trace in (6) is the product of \((1-\exp[-m^2 h_k/(4CM)])^{-1}\) minus one. Its logarithm before subtracting one is bounded by \(C_1e^{-c_1 L^2}\) from summability of \(e^{-c_2 L|k|}\) over \(\mathbb Z^3\) at \(L\ge1\). If a product has small log \(a\ge0\), its excess over one is bounded by \(a e^a\). This also bounds the centered trace up to an absolute constant.

Here is an explicit sufficient range. For \(L\ge10,\ M\ge1\), \(m\omega_k\ge2L/\sqrt5\) by integrating the derivative of \(\operatorname{arsinh}\) up to \(1/(2M)\), so \(\tanh(m\omega_k/2)>99/100\). Using \(C=2\sqrt5<9/2\), the sine bound on the lattice interval and the unit vector \((12,5)/13\) gives
\[
 x_k=\frac{m^2 h_k}{4CM}
 \ge \frac{11}{100}L\sqrt{L^2+4|k|^2}
 \ge \frac{L^2}{10}+\frac{L|k|_1}{22}.
\]
Indeed \(|k|\ge |k|_1/\sqrt3\). Thus \(x_k\ge10+5|k|_1/11\). Since \(e^{10}>20000,\ e^{5/11}>3/2\) by the exponential series, the log product is at most \((101/100)125/20000\) by the three geometric sums, using \(-\log(1-u)\le u/(1-u)\). Its excess over one is less than \(1/150\), giving (6). This range is not claimed sharp. At fixed \(m\) the zero mode alone rules out (6) as \(L\downarrow0\).

For an exact time check, the stationary Ornstein–Uhlenbeck evolution in a standardized full Fourier mode has correlation \(e^{-st(\rho_k+\nu_j)}\) by the linear generator. Thus the two observed slices at stochastic times zero and \(s\) are independent across spatial modes, with within-mode correlations
\[
              d_k(s)=
          \frac{\sum_j e^{-st(\rho_k+\nu_j)}/(\rho_k+\nu_j)}
               {\sum_j 1/(\rho_k+\nu_j)} .
\]
The cross covariance uses all temporal frequencies in the full field. Directly from the centered bivariate normal density,
\[
 \begin{aligned}
 I_{\rm slice}(s)&=\tfrac12\sum_k-\log(1-d_k(s)^2),\\
 H_{\rm slice}(s)&=I_{\rm slice}(s)+\sum_k d_k(s)/(1+d_k(s)).
 \end{aligned}                                                       \tag{8}
\]
The second equality evaluates the log density relative to independent normals on the diagonal and integrates there with a single standard normal.

Take \(s=m^2/t\) and omit \(s\) from \(d_k\). Since \(m^2\rho_k\ge L^2+4|k|^2\), \(d_k\le e^{-L^2-4|k|^2}\). Convexity gives \(-\log(1-xy)\le-y\log(1-x)\) for \(0\le x<1,\ 0\le y\le1\). Hence at all masses
\[
 I_{\rm slice}(s)\le
   \tfrac12\left(1+\frac{2}{e^8-1}\right)^3
                  \log\frac1{1-e^{-2L^2}} .                        \tag{9}
\]
Here \(\sum_{n\in\mathbb Z}e^{-8n^2}\le1+2/(e^8-1)\). For \(L\ge1\), (9) is at most \(e^{-2L^2}\), using \(-\log(1-x)\le x/(1-x)\).

For the matching orders put \(x=m\sqrt{\rho_k}\). After multiplying numerator and denominator of the formula for \(d_k\) by \(\rho_k\), its denominator is
\[
               A(x)=\sum_j\frac{x^2}{x^2+m^2\nu_j}.
\]
The numerator is between \(e^{-x^2}\) and \(e^{-x^2}\sum_{j\in\mathbb Z}e^{-16j^2}\) by centered representatives. For \(x\ge1\) one has \(A(x)\asymp1+\min(m,x)\). The upper bound follows from \(m^2\nu_j\ge16j^2\), bounding the decreasing sum by an integral, and \(A(x)\le m\). For the lower bound include the zero frequency and all \(1\le j\le\min(m/2,x/(2\pi))\), using \(m^2\nu_j\le4\pi^2j^2\). This yields
\[
 I_{\rm slice}(s)\asymp \frac{e^{-2L^2}}{(1+\min(m,L))^2},\qquad
 H_{\rm slice}(s)\asymp \frac{e^{-L^2}}{1+\min(m,L)}
                                    \qquad (L\ge1).
\]
Use the zero spatial frequency for the lower bounds and the summable spatial tails in (8) for the upper bounds. For \(0<L\le1\), \(A(L)\le1+L^2/4\) by the inverse-square sum, so
\(d_0\ge e^{-L^2}/(1+L^2/4)\ge1-5L^2/4\). The upper bound \(d_0\le e^{-L^2}\) and the uniformly summable contributions of the other spatial frequencies now give \(\log(1/L)+O(1)\) for **both** quantities as \(L\downarrow0\). There is no probability at mass zero without a separate convention for the constant mode.

### 5. The same marginal can retain a bit or forget it

Here is a compact nearest-neighbor chain test with exactly the same observation law and marginal energy in the two models. Use \(m\) circle variables in \(\mathbb R/\mathbb Z\), with unit circumference, observing the first variable. The first model has independent uniform coordinates. In the second, start with auxiliary coordinates \(x_i\) and a smooth function \(|f|\le1\) with \(f(x+1/2)=-f(x)\), equal to \(+1\) on the positive half \((0,1/2)\) and \(-1\) on the other half except on transition arcs of total length at most \(\varepsilon=m^{-6}\) around the two boundaries. For instance mollify the sign on the circle with a smooth even probability bump supported in \((-\varepsilon/4,\varepsilon/4)\). The transfer relative to uniform measure is
\[
    T(x,y)=1+(1-\varepsilon) f(x)f(y) .
\]
It is smooth, strictly positive pointwise and positive semidefinite. Write \(b_0=\int f^2,\ a=(1-\varepsilon)b_0\). The positive eigenvalues are one and \(a\). The one-point marginal on the time ring is
\[
            q(x)=\frac{1+a^m f(x)^2/b_0}{1+a^m},
                   \qquad 1/2\le q\le2
\]
for the sizes in question. Introduce the new circle coordinate \(y=H(x)=\int_0^x q(u)du\) modulo one. Use the transfer in the physical \(y\) coordinates given by
\[
             \widetilde T(H(x),H(x'))=
                         T(x,x')/\sqrt{q(x)q(x')} .
\]
Unitary change of measure preserves positivity of the operator. The Jacobians cancel the two square roots at each site, so the cyclic law is the exact pushforward and its one-site marginal is uniform. Since \(q(x+1/2)=q(x)\), the half-circle bit is preserved. Use the ordinary unit circle gradient in every \(y\) coordinate. Derivatives of a test written in \(x\) grow by at most a factor two in this metric.

With probability at least \(1-Cm\varepsilon\), all sites are outside the transition arcs and have the same sign. Indeed the arcs cost at most \(2m\varepsilon\) by the marginal. On a bond between opposite pure signs \(T=\varepsilon\), and the other \(m-1\) steps give the kernel \(1+a^{m-1}f(x)f(x')/b_0\), uniformly bounded by three. Use the exact adjacent pair density and sum over bonds.

Fix a smooth \(0\le h\le1\) equal to one on the positive half and supported also on two small adjacent strips of the negative half, of total negative length at most \(1/8\). Choose \(h\) zero elsewhere. Put \(F=\prod_i h(x_i)\). On purely positive configurations it is one with zero derivative. On purely negative configurations \(F\) and its gradient vanish unless **all** sites belong to the two strips, up to null boundaries. The latter event has probability at most \((1/4)^m\), using \(T\le2,\ {\rm Tr}T^m\ge1\) and the strip length. The product is bounded by one, and the sum of its squared derivatives in \(y\) is at most \(4m\|h'\|_\infty^2\). Consequently for \(B={\bf1}_{y_0\in(0,1/2)}\)
\[
 \|B-F\|_2^2\le C m\varepsilon+4^{-m},\qquad
               \mathcal E(F)\le C'(m^2\varepsilon+m4^{-m}).
\]
For heat time \(m^2\), the squared norm of \((I-e^{-m^2\mathcal L})^{1/2}B\) tends to zero by the triangle inequality and \(1-e^{-x}\le x\). Thus the two observed fair bits disagree with probability tending to zero and their mutual information tends to \(\log2\), by the binary error bound. In particular \(\liminf I_{\rm slice}(m^2)\ge\log2\). For independent circles, the observed heat is the usual circle heat. Its nonconstant trace at twice this time is \(2\sum_{n\ge1}e^{-8\pi^2n^2m^2}\to0\), so its information vanishes.

The size-dependent transfers become sharply varying near the arcs. This is an abstract periodic control, without a Wilson gauge structure or fixed local potential. It rules out using the common equilibrium marginal and its ordinary gradient spectrum alone in this generality.

### 6. The minimizing extensions can miss many small projections

Here is a separate obstruction to omitting the second input in (4). Use \(n=R^4\) independent pairs of standard normal coordinates, for integers \(R\ge4\). Observe the first coordinate of each pair, and give each pair the constant gradient matrix
\[
              L_1=\begin{pmatrix} R+1 & 1\\1 & 1\end{pmatrix}.
\]
This is an ordinary Euclidean Gaussian heat after a linear change of coordinates. Indeed for a pair \(z\) in these standardized coordinates take \(x=L_1^{-1/2}z\), then rotate the \(x\) axes to align the observed linear functional with the first axis. Its scale does not affect the information or the conditional projection.

The eigenvalues are \(\lambda_\pm=(R+2\pm\sqrt{R^2+4})/2\), with \(1/2\le\lambda_-\le1,\ R\le\lambda_+\le R+2\). The weight of the observed coordinate in the lower eigenvector is
\[
       p=(1-R/\sqrt{R^2+4})/2\asymp R^{-2},\qquad p\le R^{-2}.
\]
At time one its correlation is at least \(p/e\), so the total information is bounded below by \(np^2/(2e^2)\), staying away from zero.

In contrast, take any observed Hermite product of total degree \(k>0\) and normalized second norm. The corresponding space of fixed degrees in the respective pairs has only this one observed direction. Its squared spectral weights for the full operator are those of \(Z\), the sum of \(k\) independent choices of \(\lambda_-,\lambda_+\) with probabilities \(p,1-p\). This follows by expanding the observed Hermite generating functions after the orthogonal rotation. For an observed unit vector \(u\) in this space, the minimum-energy extension is proportional to \(\mathcal L^{-1}Ju\), since the single constraint is \(\langle F,Ju\rangle=1\). Its energy divided by its own squared norm is
\[
                  \frac{\mathbb E(1/Z)}{\mathbb E(1/Z^2)} .
\]
The numerator is at least \(1/(k(R+2))\). With probability at most \(2p\) more than half the choices are lower ones by Markov's inequality. Always \(Z\ge k/2\) and otherwise \(Z\ge kR/2\). Thus the denominator is at most \(12/(k^2R^2)\). The ratio is at least \(kR/24\). Therefore for every fixed \(s>0\)
\[
               \operatorname{Tr}_0 e^{-s\mathcal A}
                    \le (1-e^{-sR/24})^{-R^4}-1\longrightarrow0 .
\]
This example has no periodic transfer requirement. It tests the inference from a small minimizing-extension trace to a small observed heat information. It shows how many individually weak couplings to the omitted variables can matter together.

## Not done / not checked

GAP: Uniform Wilson estimates for the marginal spectrum, minimizing extension and low conditional prediction cost are open. Neither the Gaussian calibration nor either obstruction supplies those inputs. This argument gives no unconditional pressure bound, physical trace seed, continuum limit or mass gap.

## Resume here

In (2) test the restricted prediction map on successive low-energy spaces of the conditional-mean-zero form. Use the conditional score pairing in Section 1 to estimate its squared singular values capped at one, retaining spatial locality. Count the coupled directions before replacing this cost by a bound for all omitted modes.
