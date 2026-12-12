# YM-R370 | Retain the same trace contribution when extending all axes

## Result

For the ordinary isotropic periodic Wilson integral \(I_t(N)\) with product probability Haar at one common nonnegative coupling \(t\), write \(g(N)=\log I_t(N)\) and \(|N|=\prod_i N_i\). The finite inequalities below need just the axis symmetry and positive transfer hypotheses in Section 1. For a transverse triple \(A\), let \(p_A\) be the log top transfer eigenvalue at those fixed transverse periods and define
\[
 \begin{aligned}
 z_A(u)&=g(u,A)-u p_A=\log {\rm Tr}(T_A/\|T_A\|)^u,\\
 K(h;A)&=2g(h,A)-g(2h,A),\quad
 K(h;n,t)=K(h;(2n,2n,2n)),\quad K_b=K(b;b,t),\\
             z_*&=z_{(b,2b,2b)}(2b),\qquad D_b=K_b-z_* .
 \end{aligned}
\]
Thus \(z_*\) uses time \(2b\) and one short spatial side \(b\). For all integers \(h\ge b\ge2,\ x_i\ge 2b\) we propose the finite bound
\[
 \boxed{\displaystyle
    0\le K(h;(x_1,x_2,x_3))
          \le z_*+D_b\prod_{i=1}^3(x_i/b-1),\qquad 0\le D_b\le K_b .}
                                                                         \tag{1}
\]
In particular the factor multiplying \(K_b-D_b\) is one. Only the two original short boxes of YM-R363 and the directional normalized trace on one of them enter (1).

For the following consequences let \(t\) be large, \(L=\log t\),
\[
                 T_0=\tfrac32 L+\log L,\qquad
                           \sqrt L\le b\le c_0\sqrt t               \tag{2}
\]
with a sufficiently small fixed \(c_0>0\). Under the additional short-box inputs in Sections 3–4 for fundamental \(SU(2)\), at fixed \(t,b\) there is a number \(q\) such that **simultaneously** on all integer boxes with \(N_i\ge b\),
\[
 \boxed{\displaystyle
           T_0-C\frac{|N|}{b^4}
                  \ \le\ g(N)-q|N|\ \le\ T_0+C .}                  \tag{3}
\]
One may use \(q=p_{(b,b,b)}/b^3\). In particular, uniformly for \(n,h\ge b\),
\[
 \boxed{\begin{aligned}
     K(b;n,t)&=T_0+O((n/b)^3),\\
     0\le K(h;n,t)&\le T_0+C(n/b)^3 .
 \end{aligned}}                                                     \tag{4}
\]
The matching lower estimate in (4) concerns \(h=b\), also \(h=O(b)\) with a changed constant. We do not assert it for arbitrarily large time length. For \(b=\lfloor c_0\sqrt t\rfloor\) the upper density satisfies
\[
        \frac{K(h;n,t)}{(2n)^3}\le C\left(\frac{\log t}{n^3}
                                                       +t^{-3/2}\right),
                                                                         \tag{5}
\]
which is \(O(t^{-3/2})\) already at \(n\ge \sqrt t(\log t)^{1/3}\). This upper estimate follows from (1) under just \(K_b\le T_0+C,\ z_*\ge T_0-C\). The two-sided assertion (4) uses more short geometries.

## Labels

**conjectured**. Finite paper comparison and conditional Wilson applications. The comparison uses the moment properties of YM-R165 and the normalized trace of YM-R363. The Wilson lower bound on that trace uses the one-slice argument of YM-R365. The uniform transverse estimate at the endpoint in Section 4 is a separate hypothesis. There is no new measurement or formal replay.

## Evidence

### 1. Moment hypotheses and normalization

Assume \(g\) is real, finite and invariant under permutations of the four axes for periods at least two. In each axis at every fixed transverse triple assume a common nonzero positive semidefinite compact operator \(T_A\) with \({\rm Tr}\,T_A^2<\infty\) and
\[
                      e^{g(u,A)}={\rm Tr}\,T_A^u
                                       \quad(u\ge2\ \text{integer}).
\]
Operators for different \(A\) need not act on the same space. The ordinary Wilson construction takes half the spatial magnetic price at each end and integrates the temporal links in a crossing. Its transfer with product spatial Haar is a compact continuous-kernel operator and Hilbert–Schmidt. Positivity and permutation symmetry are those of the Wilson moment representation used in YM-R165. In the fundamental quaternion case positivity follows also by factoring the unprojected Gaussian link kernel \(e^{-t\|X-Y\|^2/2}\) with magnetic half factors as in YM-R338, then taking the commuting orthogonal projection averaging the site action. At \(t=0\) the kernel is constant. The integrated temporal crossing is this projection by Haar invariance and the cyclic integral is the Wilson trace.

For each fixed \(A\), let \(\lambda_j\) be its positive eigenvalues counted with multiplicities, \(\lambda_{\max}=\|T_A\|>0\) and \(p_A=\log\lambda_{\max}\). Then
\[
             z_A(u)=\log\sum_j(\lambda_j/\lambda_{\max})^u
\]
is nonnegative, finite and nonincreasing. In particular
\[
                          \lim_{u\to\infty}g(u,A)/u=p_A
\]
at that fixed triple and coupling, since \(z_A(u)\le z_A(2)\). The ratio \(g(u,A)/u\) decreases weakly. The differences \(g(j+1,A)-g(j,A)\) increase weakly by Cauchy on the spectral powers, and are bounded above by \(p_A\) by monotonicity of \(z_A\). Consequently \(K(h;A)\) is nonincreasing in \(h\), comparing the two increments starting at \(2h,2h+1\) with two copies of the one at \(h\). Also \(K(h;A)=2z_A(h)-z_A(2h)\ge z_A(h)\ge0\).

We will use the following consequence of ratio monotonicity. If \(A_i'\ge A_i\) in each coordinate, then
\[
             \frac{p_{A'}}{\prod A'_i}\le\frac{p_A}{\prod A_i}.     \tag{6}
\]
For each fixed \(u\) apply the ratio inequality in each of the three other axes, retaining the common \(u\). Divide by \(u\) and take the preceding limit on both sides. No uniform convergence in the transverse periods is used.

The normalization in this note is \(g=\log I_t\) throughout. If instead using \(\log Z_t=g-3|N|\log j(t)\) of YM-R354, where \(j(t)=\int e^{-t(1-\operatorname{Re}U)}dU\), replace \(T_A\) by \(j(t)^{-3\prod A_i}T_A\). This subtracts \(3(\prod A_i)\log j(t)\) from \(p_A\) and \(3\log j(t)\) from each slope per transverse volume. The normalized traces, all costs and the differences \(g(N)-q|N|\) are unchanged when both terms use the same normalization.

### 2. A finite upper bound from a single directional trace

Set \(B=(b,2b,2b,2b)\), \(C=(2b,2b,2b,2b)\), and put
\[
      q_*=\frac{p_{(b,2b,2b)}}{b(2b)^2},\qquad
                          R_*(N)=g(N)-q_*|N|.
\]
Then \(R_*(B)=z_*\), \(R_*(C)=2z_*-K_b=z_*-D_b\). The bounds on \(D_b\) follow as in YM-R363. Indeed \(2g(u,b,2b,2b)\ge g(u,2b,2b,2b)\) implies \(2p_{(b,2b,2b)}\ge p_{(2b,2b,2b)}\) after division by \(u\) and passage to the limit. Therefore
\[
        2b p_{(b,2b,2b)}\ge b p_{(2b,2b,2b)}
                         \ge g(C)-g(B),
\]
giving \(z_*\le K_b\). Also \(z_*\ge0\).

For \(x=(x_1,x_2,x_3)\) with all \(x_i\ge2b\), (6) gives
\[
                              R_*(b,x)\le z_* .                     \tag{7}
\]
Indeed lengthen the three axes of \(B\) starting at \(2b\), one at a time. The transverse triple in each step has one entry \(b\) and the other two at least \(2b\). Each increment of \(g\) in that axis is at most its limiting slope, which is at most \(q_*\) times its transverse volume by (6). This holds also for negative slopes.

For \(R_*(2b,x)\), start instead at \(C\) and extend the same axes in succession. With all other axes fixed at their current values, write \(H\) for the function \(R_*\) of the moving length. Subtracting a linear term preserves discrete convexity, so for \(u\ge2b\)
\[
             H(u)\ge (u/b-1) H(2b)-(u/b-2)H(b).                   \tag{8}
\]
By permutation the \(H(b)\) term is bounded above by (7), since the other three lengths are at least \(2b\). Thus if \(H(2b)\ge z_*-\delta\), then \(H(u)\ge z_*-(u/b-1)\delta\). Starting with \(\delta=D_b\) gives
\[
                    R_*(2b,x)\ge z_*-D_b\prod_i(x_i/b-1).
\]
Use this and (7) in \(K(b;x)=2R_*(b,x)-R_*(2b,x)\), and apply time monotonicity. This proves (1). At \(x_i=2n\), \(D_b\le2C\) under the two sufficient estimates after (5). Division by \((2n)^3\) proves (5) in that case. The same \(z_*\) remains present in every use of (8).

### 3. Matching lower estimate from short mixed boxes

Here is a version with a numerical error parameter. Write \(D_0\ge0\) for a common tolerance, without requiring it to be small. Suppose for the eight transverse triples \(A\in\{b,2b\}^3\) that
\[
                  K(b;A)\le T_0+D_0,\qquad
                    z_{(b,b,b)}(2b)\ge T_0-D_0 .                   \tag{9}
\]
Only one triple is needed in the second inequality, which we write separately from the trace used in Section 2. For this argument \(T_0\) can be any common real value.

Use \(q=p_{(b,b,b)}/b^3,\ R(N)=g(N)-q|N|\). On **all** lengths at least \(b\), the function \(R\) is nonincreasing in each coordinate by (6) and the limiting slope bound on each increment. We have
\[
   R(b,b,b,b)=z_{(b,b,b)}(b)\le K(b;(b,b,b))\le T_0+D_0,
\]
and the same value is at least \(T_0-D_0\) by monotonicity of \(z\) and (9). At a short corner, changing one coordinate from \(b\) to \(2b\) gives
\[
                         R(2b,A)=2R(b,A)-K(b;A).
\]
Starting at the all-\(b\) corner, four doublings and (9) therefore give
\(R(2b,2b,2b,2b)\ge T_0-31D_0\), by the recursion \(d\mapsto2d+1\) starting at one. On the entire integer cube \(b\le N_i\le2b\) it follows that
\[
                        T_0-31D_0\le R(N)\le T_0+D_0.
\]
Now start with each longer side truncated to \(2b\). Restore those longer sides one at a time by (8) for \(R\), using the global upper value \(T_0+D_0\) for \(H(b)\). Induction proves
\[
    T_0+D_0-32D_0\!\!\prod_{i:N_i>2b}(N_i/b-1)
                       \ \le\ R(N)\ \le\ T_0+D_0 .                  \tag{10}
\]
The empty product is one. In particular (3) holds when \(D_0\) is bounded, since all factors in \(\prod_i N_i/b\) are at least one. This proof works for intermediate integer lengths without divisibility restrictions.

For \(x_i=2n\) and \(n\ge b\), use \(2R(b,x)-R(2b,x)\) in (10). This gives the matching lower estimate
\[
         K(b;n,t)\ge T_0+D_0-64D_0(2n/b-1)^3 .
\]
Its upper estimate is \(T_0+D_0+32D_0(2n/b-1)^3\). A negative lower bound can be replaced by zero. Time monotonicity proves the upper assertion for every \(h\ge b\), and direct use of (10) gives a two-sided bound of error \(O_H(D_0(n/b)^3)\) for \(b\le h\le H b\) with fixed \(H\). This proves (4). One also obtains for the three-axis enlargement
\[
              R(b,x)\le z_x(b)\le K(b;x),
\]
where the first inequality uses (6). Thus at \(x_i=2n\) the log normalized trace at time \(b\) has the same two-sided \(T_0+O((n/b)^3)\) estimate under the bounded tolerance. In particular the leading estimate is informative when \((n/b)^3=o(\log t)\) and does not force a small absolute cost there.

At fixed coupling the simultaneous box limit of \(g(N)/|N|\) as all periods tend to infinity equals its infimum over periods at least two, by the coordinatewise ratio monotonicity. For the ordinary \(SU(2)\) normalization the quotient lies between \(-12t\) and zero, since each of the six face prices per site lies in \([0,2]\). Hence the limit \(p_\infty(t)\) is finite. For a general moment family with (9), (10) also supplies a finite lower bound when all lengths are at least \(b\), which suffices by monotonicity. At each fixed \(t,b\) with (9), divide (10) by \(|N|\) and take the simultaneous limit. This gives
\[
             q-32 D_0 b^{-4}\le p_\infty(t)\le q .                  \tag{11}
\]
In particular a bounded tolerance gives the form \(g(N)=p_\infty(t)|N|+T_0+O(|N|/b^4)\) at \(N_i\ge b\). The definition of \(q\) here uses a fixed transverse triple. No interchange of a large-period limit with the running bare parameter has been made.

### 4. Sufficient short-box inputs for the Wilson application

We give sufficient hypotheses for (9) with bounded \(D_0\) in the range (2). Use the same \(t,b\) and the ordinary four-dimensional fundamental \(SU(2)\) charts throughout. For each \(N\in\{b,2b\}^4\) use the angular domain and the unweighted, normalized fifth-norm slice of YM-R351. Use its injectivity and determinant and action estimates, and the coverage of the sixteen images by YM-R355 with failure probability \(t^{-30}\), fixing \(c_0\) sufficiently small for all the inputs. The mixed lengths meet \(b\le N_i\le2b\) including both endpoints. In addition, in the notation of YM-R365 Section 2, assume uniformly on that angular domain in each of the five shapes up to permutations that
\[
             \log(Y_N(a)/G_N(a))=|N|\beta_N(a)/t+O(1).              \tag{12}
\]
Use the coefficient estimates of YM-R360 for those same periods, so (12) equals \(|N|\beta/t+O(1)\) with common \(\beta\). In particular the oscillation at fixed \(N\) is bounded. The weaker error in YM-R354 by itself would allow an unbounded tolerance at the endpoint of (2).

#### 4.1. Trace in each direction of length \(2b\)

For \(N=(2b,A)\), \(A\in\{b,2b\}^3\), apply the proof of YM-R365 (2) with this transverse triple. We detail why no special ratio \(1:2:2\) is needed for its lower bound.

* The actual pair at lag \(b\) on the \(2b\)-ring has density \(T_A^b(X,Y)^2/{\rm Tr}\,T_A^{2b}\) relative to product spatial Haar. The square-root operator and its tag norm bound depend only on this factorization. Each wrapping sign in a spatial axis still gives the same deterministic bijection on both slices and the time sign leaves them unchanged.
* The four-dimensional volume obeys \(2b^4\le W\le16b^4\) and the spatial volume \(b^3\le V\le8b^3\). In the angle variables \(y_i=W^{1/4}{\rm Im}\,e^{a_i}\) the containing ball, the Jacobian bound and the estimates of YM-R326 (2), (10) remain uniform. The time-vector integral for the other three vectors \(z\) pays the reciprocal of \(\prod_j(1+\sqrt t\,\sigma_j(H_z))\), where \(H_z w=(w\times z_i)_i\). The common color orbit covering is unchanged. Thus a quotient ball of radius \(t^{-1/2}\) has the same upper probability \(C e^{\Delta_N}t^{-3/2}/L\), with \(\Delta_N=\mathop{\rm osc}_a\log(Y_N/G_N)\).
* The spatial gauge comparison in YM-R365 (10) uses only \(\tan(0.55\pi/N_i)\cot(\pi/N_i)\le0.55\) for each individual spatial period. The three-dimensional multiplier counting, convolution kernel estimates and normalized fourth norm in (11)–(13) there use periods comparable to \(b\). The shell count at radius \(\rho\gtrsim1/b\) is \(O((b\rho)^3)\) since all the spatial frequency spacings are comparable to \(1/b\). No equality of two of them is needed.
* The conditional Hessian lower bound on the original slice is \(ctD\) with \(D\) its ordinary Laplacian, since the Poincaré scale is \(b^2\) on each of these boxes. At each spatial frequency the time sum used in YM-R365 (15) still has length \(2b\). Its majorant \((\rho_k+1/b)^{-1}\) has \(j\)-th largest eigenvalue \(O(b j^{-1/3})\) by the same spatial count. The projected trace estimate, the centering of the slice statistic and the failure bound in (17)–(22) there therefore hold with unchanged powers. In particular \(W^{1/4}\sqrt{b/(Vt)}\le C/\sqrt t\). The tags and Schur estimate then give the same lower bound on \(z_A(2b)\).

Consequently for every such triple,
\[
        z_A(2b)\ge T_0-C-\Delta_N,\qquad z_A(2b)\le K(b;A).        \tag{13}
\]
For this last upper bound use \(z_A(2b)\le z_A(b)\le K(b;A)\) on this very same transfer. We do not use the specific upper bound of YM-R365 via a different geometry. The all-\(b\) transverse instance of (13) supplies the second inequality of (9). The mixed \(A=(b,2b,2b)\) instance gives the lower input of Section 2.

#### 4.2. Short time costs in the original normalization

Put \(W=|N|\), \(D_N\) the ordinary scalar Laplacian determinant omitting the constant, and \(c_H=(2\pi^2)^{-1}\). Under (12), as in YM-R365 Section 7 the unweighted angular integral and the chart comparison give
\[
       g(N)=W\left[3\log\!\big(c_H(2\pi/t)^{3/2}\big)
                                  +\frac{\beta}{t}\right]
                 +\tfrac32\log W-3\log D_N+T_0+O(1).               \tag{14}
\]
This is for \(g=\log I_t\), so there is **no** term \(-3W\log j(t)\) here. In detail the volume factors before angular integration are \(c_H^{3W+1} W^6 (2\pi/t)^{9(W-1)/2}\), and the angular determinant integral is comparable to \(W^{-9/2}D_N^{-3}t^{-3}L\) by YM-R326 (10). The chart and its sixteen images cost only a bounded factor by coverage. These computations involve the same counting metrics and \(\sqrt W\,|da|\) convention for all mixed boxes. The factor \(t^{9/2} t^{-3}\) yields \(t^{3/2}\).

For \(A=(A_1,A_2,A_3)\) in the short triples, write \(v\) for a centered spatial Fourier index and
\[
            \cosh\omega_v=1+2\sum_{i=1}^3\sin^2(\pi v_i/A_i).
\]
For \(v\ne0\) the scalar product on a time cycle of length \(u\) is \(4\sinh^2(u\omega_v/2)\), by multiplying \(2\cosh\omega_v-2\cos(2\pi j/u)\) over its roots of unity. For \(v=0\) and the constant omitted it is \(u^2\) by the derivative at one of \(X^u-1\). Therefore
\[
         \frac{D_{(2b,A)}}{D_{(b,A)}^2}
                   =\frac4{b^2}\prod_{v\ne0}\coth^2(b\omega_v/2)
                            \asymp b^{-2}.
\]
Indeed \(b\omega_v\ge c|v|\) uniformly at these aspect ratios by the centered sine bound and bounded \(\omega_v\). The log of the product is bounded by \(C\sum_{v\in\mathbb Z^3\setminus\{0\}}e^{-c'|v|}<\infty\). Combining twice (14) at \(b\) and once with a minus sign at \(2b\) cancels the extensive term. The volume contribution \(\tfrac32\log(b\prod A_i)-\tfrac32\log 2=6\log b+O(1)\) cancels the determinant contribution \(-6\log b+O(1)\). Hence \(K(b;A)=T_0+O(1)\), proving the first input in (9). The same calculation works in the kinetic normalization since its extensive shift cancels identically.

## Not done / not checked

GAP: The finite all-axis argument and its mixed-box application require independent review. The short-box transverse estimate (12), the coefficient and chart hypotheses, and the one-slice argument remain separate inputs. Even (5) would permit a total upper bound growing like \(M^3/(\log M)^{3/2}\) for \(h=n=L_0 M,\ t\asymp\log M\). There is no physical seed, continuum construction or mass-gap theorem here.

## Resume here

Check the distinct slopes \(q_*,q\), the sign on \(H(b)\) in (8), and the upper comparisons at arbitrary transverse lengths in (6). For the two-sided estimate check the four short-corner doublings in (9)–(10) and the ordinary zero-frequency term in the mixed determinant ratio.
