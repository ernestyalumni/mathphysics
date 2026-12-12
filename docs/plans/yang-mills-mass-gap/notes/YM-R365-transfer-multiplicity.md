# YM-R365 | Transfer multiplicity from one spatial Coulomb observable

## Result

Use the ordinary periodic four-dimensional fundamental \(SU(2)\) Wilson probability with probability Haar, coupling \(t\), unit quaternions and elementary price \(1-\operatorname{Re}U_p\). In this note the **time length is \(2b\)** and the spatial lengths are \(b,2b,2b\). The box is the permutation of \(B=(b,2b,2b,2b)\) in YM-R354. Use \(W=8b^4,\ V=4b^3,\ L=\log t\) and, for sufficiently large \(t\) with a sufficiently small fixed \(c_0>0\),
\[
                          \sqrt L\le b\le c_0\sqrt t                 \tag{1}
\]
with \(b\) an integer. Let \(T\) be the symmetric positive Wilson transfer on the spatial field relative to spatial product Haar. Use the ordinary temporal integration and half the magnetic action on each end. The kernel is continuous and nonnegative on the compact spatial field space, hence Hilbert–Schmidt. Positivity as an operator follows by the Gaussian link factorization and gauge projection of YM-R338. Let \(\lambda=\|T\|\) and
\[
                   S_{2b}^{b,2b,2b}={\rm Tr}(T/\lambda)^{2b}.
\]
With \(g\) the log Wilson integral on the indicated periods at the same coupling, set \(K_b=2g(b,2b,2b,2b)-g(2b,2b,2b,2b)\).

Use the actual fifth-norm chart of YM-R351, before any handle weighting. At fixed angle tuple \(a\) in its stated angular domain \(\mathcal A\) let \(Y(a)\) be the transverse integral with the constant action and constant Jacobian factored out, \(G_N(a)\) the corresponding centered Gaussian integral on the entire linear slice, and
\[
               \Delta_B=\mathop{\rm osc}_{a\in\mathcal A}
                                    \log\frac{Y(a)}{G_N(a)} ,
\]
where oscillation means supremum minus infimum. We propose
\[
 \boxed{\displaystyle
     \tfrac32 L+\log L-C-\Delta_B
                     \ \le\ \log S_{2b}^{b,2b,2b}\ \le\ K_b .}      \tag{2}
\]
In (2), \(C\) depends on the fixed chart constants, \(c_0\) and the constants of the cited estimates. For the lower bound take \(P=30\) in YM-R355 (3), \(c_0^{-2}\ge A_{30}\) and \(t\) so large that \(b\ge b_*\) in the deterministic implication of YM-R351. Thus \(b(\gamma+\sum T_k)\le c_*\) suffices for membership in the sixteen translated charts except on a set of Wilson probability at most \(t^{-30}\). The weaker failure estimate \(C(b/\sqrt t)^5\) alone would not suffice. The upper bound uses positivity and permutation of axes. In particular if \(\Delta_B=O(1)\) and \(K_b\le\tfrac32 L+\log L+C\), then
\[
              \log S_{2b}^{b,2b,2b}=\tfrac32 L+\log L+O(1),
                 \qquad 0\le K_b-\log S_{2b}^{b,2b,2b}\le C'.      \tag{3}
\]
Sufficient transverse estimates are specified in Section 7. Equation (2) keeps the uncertainty from this input explicit.

## Labels

**conjectured**. Paper argument for independent review. The four-dimensional inputs are the chart, coverage, convexity and determinant estimates listed here. The additional argument constructs an observable of a single spatial slice. It uses neither a fixed-frame reading of the angles from the original field nor an independence assumption between the two slices. No measurements or formal replay.

## Evidence

### 1. A block norm bound for the genuine transfer

Let \(\sigma\) be the spatial product Haar law. On the \(2b\)-ring the density of the pair of opposite spatial fields \(X_0,X_b\) relative to \(\sigma\otimes\sigma\) is
\[
                     p(X,Y)=\frac{T^b(X,Y)^2}{{\rm Tr}\,T^{2b}}.
\]
Thus the integral operator with kernel \(\sqrt p\) has squared norm \(1/S_{2b}^{b,2b,2b}\). The square root is pointwise, using nonnegativity of the transfer kernel. For a subdensity \(p_0\) and measurable finite tags \(i=i(X),j=j(Y)\) define \(P_{ij}\) by integrating \(p_0\) on the indicated pair of tags. Then
\[
                      \|\sqrt{p_0}\|\le\|(\sqrt{P_{ij}})_{ij}\| .    \tag{4}
\]
Each block has operator norm at most its Hilbert–Schmidt norm \(\sqrt{P_{ij}}\). Apply this to the bilinear form on two test vectors, taking the second norms of their restrictions to the tags. Also \(\|\sqrt{p_0}\|\le(\int p_0)^{1/2}\). For a sum dominating a density, take the sum of the respective bounds on the pointwise square roots by positivity, subadditivity and the triangle inequality.

A wrapping sign change in any spatial direction multiplies the links crossing one chosen seam in that direction by \(-1\) on every layer. It is a fixed Haar-preserving bijection on each spatial endpoint. A time wrapping sign leaves both endpoints unchanged. All sixteen choices preserve the full Wilson probability. Therefore a bound on the norm for the pair subdensity in the original chart applies also to each of its sixteen translates, even if the tags used to bound a particular translate are changed by the corresponding endpoint bijection. By YM-R355 (3) and the deterministic parts of YM-R351, after decreasing \(c_0\) the complement of their union has mass at most \(t^{-30}\). The density \(p\) is dominated by the sum of the sixteen chart subdensities and this exceptional subdensity. We incur at most a factor sixteen in the operator norm and an additional \(t^{-15}\). No sign is chosen as a function of the other endpoint inside an individual bound (4).

### 2. The unweighted chart and the spatial angle mass

Write the links in the chart as \(g_x e^{v_{x,i}}e^{a_i}g_{x+i}^{-1}\), with one pinned gauge site and the ordinary slice \(\mathscr V=\{v:\ D_1^*v=0,\ \sum_x v_{x,i}=0\}\), where \(D_1\) is the ordinary difference. Use \([v]_5=W^{-1/5}\|v\|_5\) here, the counting metric on the slice and \(\sqrt W\,|da|\) on constants. The chart has
\[
 \mathcal A=\{a:\ \max_i N_i|a_i|<0.55\pi,\quad
                     b\,{\rm dist}(a,\mathcal C)<\kappa\},\qquad
                        b[v]_5<\epsilon ,
\]
where \(\mathcal C\) is the cone of collinear tuples. Fix the small constants of YM-R351. Denote the chart action by \(S_a(v)\), the absolute density by \(J(a,v)\), and its slice Hessian of the action at zero by \(Q_a\). More explicitly, with \(q=9(W-1)\),
\[
 \begin{aligned}
        Y(a)&=\int_{b[v]_5<\epsilon}
           e^{-t(S_a(v)-S_a(0))}\frac{J(a,v)}{J(a,0)}\,dv,\qquad
     G_N(a)=(2\pi/t)^{q/2}(\det Q_a)^{-1/2},\\
        L_a&=W^{3/2}D_N^3 J(a,0)/\sqrt{\det Q_a},
 \end{aligned}
\]
where \(D_N\) is the reduced scalar Laplacian determinant. In the normalized law restricted just to the chart, the angle density relative to \(da\) is proportional to \(e^{-tS_a(0)} L_a Y(a)/G_N(a)\). We work with this normalized restriction to bound the subdensity of Section 1, since the chart mass is at most one by injectivity and YM-R351 (4).

Put \(y_i=W^{1/4}\operatorname{Im}e^{a_i}\), write \(z=(y_i)_{i\ {\rm spatial}}\in\mathbb R^9\), and call the time vector \(u\). We use \(r=t^{-1/2}\) throughout. The \(y\)'s lie in a bounded ball. By YM-R326 (2), (10), \(W^3 da\le C\,dy\) and
\[
       W^3\int_{\mathcal A} e^{-tS_a(0)} L_a\,da\ge c t^{-3} L,
       \qquad
       e^{-tS_a(0)} L_a
             \le C\exp\!\left(-c t\sum_{i<j}|y_i\times y_j|^2\right).
\]
Indeed \(S_a(0)=2\sum_{i<j}|y_i\times y_j|^2\), and the logarithmic determinant error \(C\log(2b)\sqrt{S_a(0)}\) is absorbed in half the price with bounded loss under (1). Define
\[
        H_z w=(w\times z_i)_{i\ {\rm spatial}},\qquad
        D_r(z)=\prod_{\ell=1}^3(1+\sigma_\ell(H_z)/r)
\]
using singular values including zeros. Integrating \(u\) over its bounded range in principal coordinates of \(H_z^*H_z\) costs at most \(C/D_r(z)\), by the time-space cross terms in the last display. Thus the marginal density of \(z\) is bounded above by
\[
                         C e^{\Delta_B}\,t^3/(L D_r(z)).           \tag{5}
\]

Use the quotient distance \(d(z,z')=\min_{R\in SO(3)}|z-R z'|\) on spatial triples, with common color rotations. For every \(z_*\in\mathbb R^9\) the angular probability obeys
\[
                        \Pr_{\rm chart}\{d(z,z_*)\le r\}
                                  \le C e^{\Delta_B} t^{-3/2}/L .  \tag{6}
\]
Here is the compensation for small orbits and stabilizers. The orbit of \(z_*\) can be covered by \(C D_r(z_*)\) Euclidean balls of radius \(r\). To see this, normalized Haar rotations sending \(z_*\) within \(r/3\) of itself have probability at least \(c/D_r(z_*)\). Near identity write a rotation as \(\exp(w\times)\). Its displacement is at most \(|H_{z_*} w|\) by integrating the rotated tangent. In principal coordinates take \(|w_\ell|\le c_1/(1+\sigma_\ell(H_{z_*})/r)\) with sufficiently small fixed \(c_1\). The exponential map has Haar density bounded below in this small coordinate ball. The same probability bound holds about every point of the orbit by invariance. A maximal \(r\)-separated set of orbit points gives the cover by disjointness of the smaller balls in orbit measure. The \(r\)-neighborhood thus has Euclidean volume at most \(C r^9 D_r(z_*)\). Throughout it \(D_r(z)\) is comparable with \(D_r(z_*)\) since the singular values change by at most \(C r\) after an aligning rotation, by the operator norm bound on \(H_z-H_{Rz_*}\). Equation (5) proves (6) as \(r^9 t^3=t^{-3/2}\). No lower rank or angular exclusion on \(z_*\) was used.

### 3. The statistic on a single spatial slice

On the spatial torus use \([f]_p=V^{-1/p}\|f\|_p\) with counting norms, including all indicated components, and \(\langle f\rangle=V^{-1}\sum_x f_x\). Write \(\nabla_i f=f_x-f_{x+i}\) and \(\nabla^*\) for its adjoint. For a spatial field \(X\) take all absolute minimizers over spatial site quaternions \(h\) of
\[
                \mathcal E_X(h)=\sum_{x,i}
                            (1-\operatorname{Re}(h_x X_{x,i} h_{x+i}^{-1})).
\]
This is minimization over unit quaternions, with no pin. For each such minimizer take the triple
\[
                   W^{1/4}\left\langle
                              \operatorname{Im}(h_x X_{x,i} h_{x+i}^{-1})
                                                          \right\rangle_i .
                                                                         \tag{7}
\]
The subscript \(i\) means one mean for each of the three spatial directions. The set of triples is invariant under a gauge change of the input field and is stable under common rotations. It is nonempty and compact by continuity. Section 6 below makes a finite measurable choice even if there are inequivalent minimizers.

We first prove a deterministic result. Write \(A_i=e^{a_i}=c_i+s_i\), \(c_i\) real and \(s_i\) imaginary, with \(N_i|a_i|\le0.55\pi\) and \(N_i\in[b,2b]\) the spatial periods. For
\[
            X_{x,i}=e^{v_{x,i}} A_i,\qquad b[v]_4\le\eta             \tag{8}
\]
at sufficiently small fixed \(\eta>0\), all minimizing fields differ only by a constant left multiplication. One minimizer has the form \(h=\sqrt{1-|\xi|^2}+\xi\) with \(\langle \xi\rangle=0\) and
\[
             [\nabla\xi]_4\le C[v]_4,\qquad
             \|\xi\|_\infty\le C b[v]_4 .
\]
For two such inputs at the same \(a\), with a tilde designating the second solution, one has
\[
 \begin{aligned}
       [\nabla(\xi-\widetilde\xi)]_2
                    + b^{-1}[\xi-\widetilde\xi]_4 &\le C[v-\widetilde v]_2,\\
       \left|\langle h_x X_{x,i}h_{x+i}^{-1}\rangle
          -\langle\widetilde h_x\widetilde X_{x,i}
                                    \widetilde h_{x+i}^{-1}\rangle\right|
                                                &\le C[v-\widetilde v]_2.
 \end{aligned}                                                       \tag{9}
\]
No spatial divergence or mean condition on \(v\) is required here.

#### 3.1. Linear estimates

The equation for stationarity of the transformed field \(B_i=h_x X_{x,i} h_{x+i}^{-1}\) is \(\nabla^*\operatorname{Im}B=0\) by left variations at the sites. The linearized imaginary field in \(\xi\) at \(v=\xi=0\) has operator
\[
             (T_A\xi)_{x,i}=c_i(\xi_x-\xi_{x+i})
                                       +(\xi_x+\xi_{x+i})\times s_i .
\]
For a nonzero spatial frequency \(k\) put \(\rho_k^2=\sum_i |1-e^{{\rm i} k_i}|^2\). The symbol of \(D_A=\nabla^*T_A\) is Hermitian with
\[
                         c \rho_k^2 I\preceq D_A(k)\preceq C\rho_k^2 I.
\]
Indeed the skew matrices in the second term enter with coefficients \(2{\rm i}\sin k_i\). Whenever \(k_i\ne0\) modulo \(2\pi\),
\[
       \frac{2|\sin k_i|\,|s_i|}{c_i |1-e^{{\rm i} k_i}|^2}
          \le \tan(0.55\pi/N_i)\cot(\pi/N_i)\le0.55 .
                                                                         \tag{10}
\]
Use convexity of tangent on the positive range, with \(N_i\ge3\), and the uniform positive lower bound on \(c_i\). A zero coordinate makes no contribution.

The operator \(\nabla D_A^{-1}\nabla^*\) on the nonconstant modes, zero at the constant, is bounded uniformly on the second and fourth counting norms. Also for each mean-zero array \(u\)
\[
                \|u\|_\infty\le C b[\nabla u]_4,\qquad
                               [u]_4\le C b[\nabla u]_2.           \tag{11}
\]
For detail, the kernel argument of YM-R351 Section 3 in three spatial dimensions works as follows. Outside \(|k|\le C_1/b\) the continuous symbol has the same positive lower bound by the perturbation \(O(\rho_k/b)\) of its scalar leading part, for large fixed \(C_1\). Derivatives of order \(j\le6\) of \(D_A(k)\) are \(O(\rho_k^{2-j})\) there. Thus on a dyadic annulus of radius \(R\gtrsim C_1/b\) the order-zero symbol above, the symbol after one spatial difference, and the ordinary \((\nabla^*\nabla)^{-1}\nabla^*\) have derivative bounds \(C R^{l-j}\) with \(l=0,1,-1\), respectively. Use a smooth dyadic decomposition, starting high enough to allow six grid shifts within the regular range. The bounded number of remaining low frequencies give \(O(b^{-3-l})\) in each counting kernel by (10) and the ordinary symbol. On each regular annulus counting the \(O((bR)^3)\) indices and dividing by \(V\) gives \(C R^{3+l}\). Six differences in frequency along an axis of maximum site distance \(d(x,0)\) give the additional decay \((R d(x,0))^{-6}\) by periodic summation by parts and the derivative bounds. Here \(d(x,0)\) for sites is the maximum circular coordinate distance. Summing the better estimates gives \(C(1+d(x,0))^{-3-l}\). For the ordinary inverse the kernel has counting norm at exponent \(4/3\) at most \(C b^{1/4}\) by shells. Apply Hölder to obtain the supremum and Young's convolution inequality from second to fourth norm for the other bound in (11), converting the normalizations.

For the fourth-norm multiplier bound, the order-zero kernel and its first difference have orders \(-3,-4\) in site distance, and the second norm is bounded by (10). Here is the threshold argument for each component and its adjoint. Above the mean absolute value of an input \(f\), at threshold \(\lambda_0\), take maximal cells of average \(|f|>\lambda_0\) on the nested halving partitions with floor endpoints of YM-R351 Section 1. Use half-open sets down to singletons. They have bounded aspect and bounded parent-to-child ratio, and total count of sites at most \(\|f\|_1/\lambda_0\). Replacing \(f\) on these cells by the corresponding mean gives squared second norm at most \(C\lambda_0\|f\|_1\), treated by the second norm bound. Subtract the kernel at one cell site in each remaining mean-zero piece. Outside a fixed enlargement of each cell the kernel difference is bounded by \(C R_Q(1+d)^{-4}\) with \(R_Q\) its maximum side length and \(d\) distance to that site. Its exterior sum is bounded by a constant. The enlarged cells cost \(C\|f\|_1/\lambda_0\) sites. This proves the weak first-norm bound at all thresholds, the smaller ones being immediate. Split \(f\) at each threshold into entries above it and the rest, apply this bound and the squared second norm bound, respectively, and integrate the tail against \(\lambda_0^{p-1}d\lambda_0\) at \(p=4/3\). The resulting two scalar integrals per entry are bounded by \(C|f_x|^p\), from powers \(p-2\) below \(|f_x|\) and \(p-3\) above. Duality gives the stated fourth norm.

#### 3.2. Solution and global minimization

Put \(l_i=X_i-A_i\) at each edge and expand
\[
        \operatorname{Im}B_i=s_i+(T_A\xi)_i+\operatorname{Im}l_i+R_i(v,\xi).
\]
On \(b[\nabla\xi]_4,b[\nabla\widetilde\xi]_4\le C_2\eta\) and (8), with \(\eta\) small depending on \(C_2\), the remainder obeys for \(p=2,4\)
\[
       [R(v,\xi)-R(v,\widetilde\xi)]_p
                 \le C(1+C_2)\eta[\nabla(\xi-\widetilde\xi)]_p,
           \qquad R(v,0)=0 .                                       \tag{12}
\]
Indeed the scalar part \(c_i h_x h_{x+i}^{-1}\) after removing its linear term has imaginary remainder bounded by \(C (|\xi_x|+|\xi_{x+i}|)|\nabla_i\xi|\), with the analogous product difference estimate by smoothness and vanishing on the diagonal. The part containing \(s_i\) has quadratic remainder with coefficient \(C/b\), and \(h_x l_i h_{x+i}^{-1}-l_i\) has Lipschitz coefficient \(C|l_i|\) in the two site values. Thus the difference bound uses the supremum of the two fields times the gradient difference plus
\[
       C\big([\nabla\xi]_4+[\nabla\widetilde\xi]_4+
             b^{-1}(\|\xi\|_\infty+\|\widetilde\xi\|_\infty)+[v]_4\big)
                                      [\xi-\widetilde\xi]_{p'}
\]
with \(p'=4\) for \(p=2\), and supremum in place of the last norm for \(p=4\). Equation (11) proves (12). Varying \(v\) at a fixed \(\xi\) changes the entire imaginary field in second norm by at most \(C[v-\widetilde v]_2\).

Solve the stationarity equation by the map
\[
                 \xi\longmapsto
              -D_A^{-1}\nabla^*(\operatorname{Im}l+R(v,\xi))
\]
on the mean-zero ball just specified. Choose \(C_2\) large first, then \(\eta\) small. The fourth-norm bound and (12) give a contraction in gradient fourth norm preserving the ball and yielding the two claimed size bounds. Subtract two equations at different \(v\) and apply the second-norm bound and (12), absorbing the small term. This proves the first line of (9). In particular with \(w=h-1\) one has
\[
      \|w\|_\infty\le C\eta,\quad [\nabla w]_4\le C\eta/b,\quad
     [\nabla(w-\widetilde w)]_2+b^{-1}[w-\widetilde w]_4
                                         \le C[v-\widetilde v]_2 .  \tag{13}
\]
For the gradient difference use the smooth formula for \(h\), the first bound of (9), and Hölder with the two fourth norms. Also
\([B-A]_4\le C\eta/b\), by the gradient of \(h\), the term \(h_x s_i-s_i h_{x+i}\) of size \(O(\eta/b)\), and \(l_i\). Hence \(\max|B_i-A_i|\le C\eta b^{-1/4}\).

To see global minimality, take any other gauge \(k\) applied to \(B\). With the real quaternion inner product,
\[
 \mathcal E_B(k)-\mathcal E_B(1)
   =\tfrac12\sum_{x,i}\operatorname{Re} B_i |\nabla_i k|^2
              -\sum_{x,i}\langle k_x\operatorname{Im} B_i,k_{x+i}\rangle .
\]
For \(B=A\) this is at least \(c\|\nabla k\|_2^2\). Right multiplication by \(s_i\) is skew on real quaternions, so the second sum on a Fourier component costs at most \(|s_i|\,|\sin k_i^{\rm freq}|\) times its squared norm. Apply (10). For \(B-A\) the real error costs \(C\eta\|\nabla k\|_2^2\). In the imaginary sum replace \(k\) by \(k-\langle k\rangle\) at both ends, since the mixed terms vanish by stationarity and the constant-constant terms by skewness. The second factor may then be replaced by its difference from the first site's value, again by skewness. The resulting bound is
\[
          V[\operatorname{Im}(B-A)]_4 [k-\langle k\rangle]_4
                     [\nabla k]_2\le C\eta\|\nabla k\|_2^2
\]
by (11). Thus equality requires \(k\) constant. This proves the assertion about every absolute minimizer, without relying on continuation to select among local minima.

Finally denote quaternion conjugation by a star and put \(\alpha_i=A_i-1\). At an edge with head \(y=x+i\),
\[
 \begin{aligned}
        B_i-A_i={}&l_i+(w_x-w_y)+(w_x-w_y)w_y^*\\
                 &+w_x\alpha_i+\alpha_i w_y^*+w_x\alpha_i w_y^*\\
                 &+w_x l_i+l_i w_y^*+w_x l_i w_y^* .
 \end{aligned}                                                       \tag{14}
\]
This uses \(h_x h_y^{-1}-1=(w_x-w_y)(1+w_y^*)\). The spatial mean of \(w_x-w_y\) vanishes. In the difference of the remaining averages use (13), \(|\alpha_i|\le C/b,\ [l]_4\le C\eta/b\) and \([l-\widetilde l]_2\le C[v-\widetilde v]_2\). For example the first product difference costs \(C[\nabla(w-\widetilde w)]_2\|w\|_\infty+C[\nabla\widetilde w]_2[w-\widetilde w]_2\). Each contribution is \(O([v-\widetilde v]_2)\), proving the last bound of (9).

### 4. Conditional slice fluctuations

Fix any \(a\in\mathcal A\) and use the transverse probability in \(Y(a)\). The imposed fifth norm is a convex domain in the four-dimensional transverse slice. By YM-R351 (2), \(tS_a-\log J\) has Hessian at least \(c t D\), with \(D\) the ordinary positive Laplacian on the slice. Indeed the Jacobian loss is \(C I\), absorbed since \(D\ge c b^{-2}I\) there and \(c_0\) in (1) is sufficiently small. There is no handle cutoff in this law. Moving from pinned to mean-zero gauge columns changes the Jacobian by a constant as in YM-R354 Section 2, since a common gauge column is a simultaneous conjugation of angle and slice variables. The resulting law is invariant under all lattice translations, so every \(v\)-entry has mean zero by the slice constraints.

Restrict \(v\) to the spatial links of one specified layer and call this array \(v^{\rm s}\). With \(\rho_k\) as in Section 3, let \(\Lambda\) on the spatial arrays be the scalar Fourier multiplier
\[
                            \Lambda(k)=(\rho_k+1/b)^{-1}I .
\]
For Lipschitz \(f\) in these entries the convex variance inequality yields
\[
         {\rm Var}_a f(v^{\rm s})\le
             \frac C t\,\mathbb E_a\langle df,\Lambda df\rangle .   \tag{15}
\]
The four-dimensional inequality follows from the Hessian bound by the convex-domain variance estimate used in YM-R351, after the linear metric change. Apply it to the restriction, and bound the projected inverse \(D^{-1}\) by the unprojected scalar inverse with the ordinary zero mode omitted, since the projection commutes with \(D\). On spatial frequency \(k\) this gives the upper bound
\[
        \frac1{2b}\sum_{\substack{0\le l<2b\\(k,l)\ne(0,0)}}
              \frac1{\rho_k^2+4\sin^2(\pi l/(2b))}
                        \le\frac C{\rho_k+1/b}.
\]
For \(k\ne0\) compare the nonzero \(l\)'s with the integral of the decreasing resolvent and use \(\rho_k\ge c/b\) for the \(l=0\) term. For \(k=0\) sum the reciprocal squares with \(l=0\) omitted. Smooth approximation on the spatial arrays justifies (15) for the Lipschitz estimates below.

The diagonal entries of \(\Lambda\) are bounded by the three-dimensional shell count. In particular each entry of \(v^{\rm s}\) has fixed-order moments \(O_p(t^{-p/2})\). More generally, if \(\|\Lambda^{1/2}df\|\le M\), then for fixed even \(p\ge2\)
\[
                \mathbb E_a|f-\mathbb E_a f|^p\le C_p M^p t^{-p/2}.
                                                                         \tag{16}
\]
Apply (15) to the \(p/2\)-th power of the absolute centered variable. Bound the square of its mean by the second moment of the centered variable times the \((p-2)\)-th absolute moment by Cauchy, and induct. The fourth norm \([v^{\rm s}]_4\) has mean at most \(C/\sqrt t\) and Euclidean Lipschitz constant \(V^{-1/4}\), thus \(M\le C b^{1/2} V^{-1/4}\le C b^{-1/4}\). Decrease \(c_0\) so the mean is at most \(\eta/(2b)\). By (16)
\[
             \Pr_a\{b[v^{\rm s}]_4>\eta\}
                   \le C_p(b^{3/4}/\sqrt t)^p\le C_p t^{-p/8}.     \tag{17}
\]
In particular take \(p=256\). We discard fields failing (8) on either endpoint layer at total conditional probability \(O(t^{-32})\).

The next estimate is important for centering the statistic. A worst-case derivative bound using only \(\|\Lambda\|\le b\) on **every** spatial frequency would be too expensive for the products in (14). Define the map on all spatial arrays by first applying the Euclidean nearest-point projection onto the closed convex ball (8), which is a contraction commuting with translations, then solving Section 3. Denote by \(w\) this extended output \(h-1\). For each of the arrays
\[
                f=w,\qquad w_{x+i},\qquad w_x\otimes w_{x+i}
\]
the map \(v^{\rm s}\mapsto\nabla f\) is Lipschitz in counting second norms with constant \(C\) independent of \(b\). For the first two this follows from (13). For the product use the difference rule and the uniform bound on \(w\), with the additional products costing at most \(C[w-\widetilde w]_4([\nabla w]_4+[\nabla\widetilde w]_4)\) in normalized second norm. The estimates also hold for conjugates or fixed components. All these maps commute with translations by uniqueness in the contraction ball. Hence \(\mathbb E_a\nabla f=0\).

For dyadic shells \(\rho\le\rho_k<2\rho\) of nonzero spatial frequencies let \(P_\rho\) be the orthogonal projection, with the lowest shell at a fixed constant times \(1/b\), grouping partial shells at the ends. Its rank on any arrays here is at most \(C(b\rho)^3\). We have
\[
 \begin{aligned}
       \mathbb E_a[P_\rho\nabla f]_2^2
           +\mathbb E_a[P_\rho v^{\rm s}]_2^2&\le C\rho^2/t,\\
                 \mathbb E_a[P_\rho f]_2^2&\le C/t .                \tag{18}
 \end{aligned}
\]
For the first term, the expectation of the squared projected norm is the normalized sum of coordinate variances plus \([P_\rho\mathbb E_a\nabla f]_2^2\). The latter vanishes because the projection onto the closed convex set used to extend the map commutes with spatial translations, making the mean constant, and the shell excludes zero. To see the bound on the variances, the \(j\)-th largest eigenvalue of \(\Lambda\), with fixed component multiplicities, is at most \(C b j^{-1/3}\) by counting spatial frequencies, including zero. For the derivative \(J_f\) of the map to \(\nabla f\), (15) summed on the projected output gives an upper bound
\[
        \frac C{Vt}\mathbb E_a\,{\rm Tr}
                           (\Lambda J_f^*P_\rho J_f)
           \le \frac{C b}{Vt}\big(C(b\rho)^3\big)^{2/3}
           \le C'\rho^2/t.
\]
Indeed \(J_f^*P_\rho J_f\) is positive, has bounded norm and rank at most that of \(P_\rho\). Its trace against \(\Lambda\) is bounded by a constant times the sum of that many largest eigenvalues, by expanding its eigenvectors in the eigenbasis of \(\Lambda\). This argument can be applied after smooth convolution of the Lipschitz map before passing to the limit, preserving the derivative norm. The same trace bound applies to the identity map on \(v^{\rm s}\). The last line of (18) follows from \(\|\widehat{\nabla f}(k)\|=\rho_k|\widehat f(k)|\). This is a variance calculation for nonlinear maps of one slice. It requires no independence of different momenta.

### 5. The bias of the gauge-fixed spatial mean

For brevity use \(v=v^{\rm s}\) in this section. Let \(m_i(v)\) be the imaginary part of \(\langle B_i\rangle\) from Section 3 with the nearest-point projection just described. The Euclidean Lipschitz constant is \(C/\sqrt V\) by (9), so
\[
         \big(\mathbb E_a|m_i-\mathbb E_a m_i|^p\big)^{1/p}
                    \le C_p\sqrt{b/(Vt)}\le C'_p/(b\sqrt t).       \tag{19}
\]
We claim also
\[
                     |\mathbb E_a m_i-s_i|\le C/(b\sqrt t).       \tag{20}
\]

Here are details of the nonlinear terms. Write \(\mathcal G\) for the success event of this spatial slice in (17), so on \(\mathcal G\) the projection does nothing. The mean discrepancy is bounded by a fixed constant on its complement, which costs \(O(t^{-32})\). Apply (14) on \(\mathcal G\), using the extended arrays globally in the moment bounds. From (15) on the constant spatial coefficient and the zero mean of each \(v\)-entry,
\[
                \mathbb E_a|\langle v_i\rangle|^2\le C b/(Vt).
\]
Also \(\mathbb E_a[v]_2^2\le C/t\). In each occurrence of \(l_i\) in (14), including the terms with \(w\), replace it by \(v_i A_i\) at a cost at most \(C\mathbb E_a[v]_2^2\) in absolute mean by the exponential Taylor bound and \(\|w\|_\infty\le C\eta\). In particular the term \(l_i\) itself has the desired mean bound.

For any array \(f\) of (18), the spatial average of a componentwise product of \(v_i\) and \(f\) has expected absolute value on success, with the indicator retained, at most
\[
   C\mathbb E_a|\langle v_i\rangle|
      + C\sum_\rho
          \big(\mathbb E_a[P_\rho v]_2^2\big)^{1/2}
          \big(\mathbb E_a[P_\rho f]_2^2\big)^{1/2}
          \le C/(b\sqrt t)+C/t .                                  \tag{21}
\]
The constant coefficient of \(f\) is bounded. In the other terms use spatial Parseval at each field, since the shells are invariant under reversal, then Cauchy in probability after taking absolute values. The sum \(\sum_\rho\rho\) is bounded. This treats the entire last line of (14) after the linear replacement of \(l_i\). The mean of \((w_x-w_y)w_y^*\) costs \(C/t\) by the same shell bound for \(\nabla w\) and the shifted \(w\), without a constant-mode term.

For the terms containing \(\alpha_i\), the spatial mean of the imaginary part of \(w\) vanishes by construction, and \(\operatorname{Re}w_x=-|w_x|^2/2\). Thus all three terms together cost at most \(C b^{-1}\mathbb E_a[w]_2^2\). The constant coefficient obeys \(|\langle w\rangle|^2=[w]_2^4/4\le C\eta^2[w]_2^2\). Absorb it when bounding the total second norm by the sum of the nonzero shells of (18). This gives \(\mathbb E_a[w]_2^2\le C\log(2b)/t\). As \(b\le\sqrt t\), all the stated costs are \(O(1/(b\sqrt t))\), proving (20).

Consequently for either specified slice, with \(m=(m_i)_{i\ {\rm spatial}}\) and the original \(z\) of Section 2, for every fixed even \(p\)
\[
    \Pr_a\{\mathcal G,\ |W^{1/4}m-z|>u r\}\le C_p(1+u)^{-p},
                                                        \qquad u\ge0 .  \tag{22}
\]
This follows by (19)–(20) and \(W^{1/4}\asymp b\). On success, undoing the four-dimensional gauge only permutes the minimizing spatial gauges. Thus (22) bounds the quotient distance of (7) to \(z\) for the **actual spatial field**. We use the chart angle as an analysis variable only. The observable in (7) uses just its input slice.

### 6. Finite tags and the operator norm

Take a maximal \(r\)-separated list of orbits with representatives \(z_i\) in the closed ball of radius \(2W^{1/4}\) in \(\mathbb R^9\). This covers every possible triple (7) to distance \(r\) in the quotient. For any center \(z_*\), the number of indices with \(d(z_i,z_*)\le R r\) is at most \(C(1+R)^9\). Indeed rotate those representatives to lie in an ordinary ball about \(z_*\). They remain separated by at least \(r\) in Euclidean norm. The same packing argument gives a cover of any quotient ball of radius \(R r\) by at most \(C(1+R)^9\) quotient balls of radius \(r\).

Give a spatial field the first index for which some minimizing gauge has triple (7) within quotient distance \(r\) of \(z_i\). For each index the existence condition is closed. The minimum energy is continuous in the field by compactness and continuity, and projection of the corresponding closed set of pairs of field and gauge is closed by compactness. This defines Borel tags independent of the choice of gauge of the input. On success all minimizing gauges give just one orbit by Section 3.

Use the pair subdensity of the chart with success at both endpoints. The excluded part of the normalized chart law has mass at most \(C t^{-32}\) by (17), hence adds \(O(t^{-16})\) in the operator bound. Put \(d_i=d(z_i,z)/r,\ D_{ij}=d(z_i,z_j)/r\). At fixed \(a\), (22) with \(p=128\) bounds the marginal probability of success and tag \(i\) by \(C(1+d_i)^{-128}\), since the tag itself contributes at most \(r\) to the distance. Cauchy gives the joint bound for success and tags \(i,j\)
\[
         C(1+d_i)^{-64}(1+d_j)^{-64}
                 \le C(1+D_{ij})^{-32}(1+d_i)^{-32}.
\]
We have used \(1+D_{ij}\le(1+d_i)(1+d_j)\). Integrating in \(a\), (6) and the covering bound on quotient balls give
\[
                  P_{ij}\le C e^{\Delta_B}\frac{t^{-3/2}}L
                                            (1+D_{ij})^{-32} .      \tag{23}
\]
Indeed the integral of \((1+d_i)^{-32}\) is bounded by the right side of (6) times \(C\sum_{l\ge0}(1+l)^{-32}(2+l)^9\). The constants do not depend on the total number of tags. Both row and column sums of \(((1+D_{ij})^{-16})\) are bounded by the same packing argument. Thus (4) and the Schur bound on the matrix of pointwise square roots give
\[
                \|\sqrt{p_{\rm chart}}\|
                     \le C e^{\Delta_B/2}t^{-3/4}L^{-1/2}
                                                     +C t^{-16}.
\]
Here the chart may have its original mass since that only decreases the norm. Apply the sixteen fixed translates and the exceptional mass estimate of Section 1. The exceptional terms are absorbed since \(\Delta_B\ge0\). Squaring and taking logs proves the lower bound of (2).

### 7. The upper bound and the remaining pressure input

Write \(F(u)=g(u,b,2b,2b)\) and \(G(u)=g(u,2b,2b,2b)\) for the log integrals at the same coupling. Permutation gives \(F(2b)=G(b)\). By the nonnegative moment inequality on the second axis, \(2F(u)\ge G(u)\) at each positive integer \(u\). By spectral representation the limiting slopes \(f_\infty=\lim F(u)/u\) and \(g_\infty=\lim G(u)/u\) are the log top eigenvalues in the corresponding directions. In particular \(f_\infty=\log\lambda\). Discrete convexity of \(G\), as in YM-R165 Section 1, gives
\[
            2b f_\infty\ge b g_\infty\ge G(2b)-G(b).
\]
Consequently
\[
            \log S_{2b}^{b,2b,2b}
               =F(2b)-2b f_\infty
                    \le 2G(b)-G(2b)=K_b .
\]
This argument does not compare two rings on different couplings.

For clarity, a sufficient analytic hypothesis for (3) is, on both \(B\) and \(C=(2b,2b,2b,2b)\) and on the full chart of Section 2 there,
\[
                \log(Y(a)/G_N(a))=W\beta_N(a)/t+O(1)               \tag{24}
\]
uniformly at (1), where \(\beta_N\) is the coefficient of YM-R327. The spatial role of the shorter axis on \(B\) changes nothing in this hypothesis. By YM-R360 (1) the right side is then \(W\beta/t+O(1)\) on each box with the same \(\beta\), giving \(\Delta_B=O(1)\). To see the other requirement, the injective chart with its sixteen translates and coverage from YM-R355 compares each integral with its unweighted chart integral within a fixed factor. The metric and Haar powers are those of YM-R354 and the angular comparison is YM-R326 (10). With the one-link normalization \(j(t)=\int e^{-t(1-\operatorname{Re}u)}du\) this gives
\[
 \log\frac{I_N}{j(t)^{3W}}
    =W\left[3\log\left(\frac{(2\pi^2)^{-1}(2\pi/t)^{3/2}}{j(t)}\right)
                                      +\frac{\beta}{t}\right]
           +\tfrac32\log W+\tfrac32 L-3\log D_N+\log L+O(1).
\]
The common extensive term cancels in \(K_b\). By YM-R346 Section 3 the scalar determinant ratio \(D_C/D_B^2=4/(b^2\Phi_b(2b))\) has \(\Phi_b(2b)\) bounded above and below by positive constants. Its logarithmic size term cancels that from the two volume factors. Hence \(K_b=\tfrac32 L+\log L+O(1)\), which proves (3) under (24) and the indicated inputs. A mere bound \(K_b=O(\log t)\) does not substitute for the oscillation control in (2). In particular the \(O(W L/t^2)\) remainder of YM-R354 (3) alone need not be bounded when \(b\asymp\sqrt t\).

## Not done / not checked

GAP: The global minimizing-gauge proof, shell variance estimate for a nonlinear gauge, orbit volume bound and sign comparison require independent review. The sufficient uniform transverse bound (24) is a separate input. Equation (3) concerns the effective multiplicity on a short box. It gives no assertion about a physical transfer gap or a continuum construction.

## Resume here

Check the strict factor in (10), both mean-zero subtractions in Section 3, the projected covariance rank bound in (18), the mixed bilinear terms in (21), and the cancellation of singular-value factors in (6). In applying (4), use the opposite layers at lag \(b\) on a ring of length \(2b\) with one **spatial** length \(b\). Each sign translate may use its own deterministic endpoint tags.
