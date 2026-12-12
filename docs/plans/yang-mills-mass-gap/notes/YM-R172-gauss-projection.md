# YM-R172 | Comparing temporal gauge with the physical transfer, uniformly in the endpoints

## Result

For the four-dimensional fundamental \(SU(2)\) Wilson action the unprojected transfer kernel at time \(m\) differs from the projected one by a relative error bounded in terms of the number of **spatial sites** and a one-link Fourier estimate. The bound is uniform over both endpoint fields. At \(t\sim a\log M\), \(m=LM\) with fixed \(a,L>0\) and polynomially many sites, the error decays faster than every inverse power of \(M\). On a fixed spatial box the spectrum discarded by site gauge averaging has radius at most \(I_2(6t)/I_1(6t)\) times the top eigenvalue. A stronger sector estimate takes account of the positions and representations of the site charges.

This leaves the spectrum **inside** the gauge-invariant space unresolved, including its nontrivial electric center sectors.

## Labels

**conjectured**. Paper argument developed with a parallel Codex investigation. The one-link analysis uses YM-R16, YM-R71 and YM-R94. The auxiliary transfer is the one in YM-R96. We give the details needed for the comparison. No measurements or hypothesis of physical mixing.

## Evidence

### 1. Which kernel is projected

Use a periodic spatial box with three integer sides at least two, \(V\) sites, \(3V\) positively oriented links, and probability Haar product \(dx\) on link fields. The local group \(A=SU(2)^V\) acts by
\((g x)_e=g_{\mathrm{tail}(e)}x_e g_{\mathrm{head}(e)}^{-1}\).
Use unit quaternions with \(x\cdot y=\operatorname{Re}(x\bar y)\). Let \(S_s(x)\) be the sum of \(1-\operatorname{Re}x_p\) on all positive spatial plaquettes and fix \(t\ge0\). Set
\[
 D(x,y)=\exp\!\left[-\frac t2(S_s(x)+S_s(y))
                     -t\sum_e(1-x_e\cdot y_e)\right],
 \quad Pf(x)=\int_A f(gx)\,dg,\quad T=DP=PD .
\]
Both operators have continuous strictly positive kernels. Simultaneous site transformations preserve \(D\), so \(P\) commutes with it. The kernel \(e^{t x\cdot y}\) is positive semidefinite by the tensor-power expansion. Its feature vector has squared norm \(e^t\). Products, the constant shifts and the spatial factors give a feature vector for \(D\) of squared norm \(D(x,x)\le1\). Integration of the feature vector against a square-integrable function is Hilbert–Schmidt by Parseval. Thus \(D\) is a positive trace-class operator. So is \(T\), with zero action on the orthogonal complement of \(P\). The traces are integrals on the diagonal, by the feature representation for one step (use the averaged feature for \(T\)) and by kernel multiplication for longer times.

The kernel \(T(x,y)=\int_A D(x,gy)\,dg\) integrates one layer of temporal links. The square roots of the spatial weights combine on joining layers. Consequently \(Z_m=\operatorname{Tr}T^m\) is exactly the periodic Wilson partition integral on the box with time length \(m\), including the product Haar and constant-price factors. Write \(Z_m^D=\operatorname{Tr}D^m\). This last trace closes the unprojected kernel directly.

### 2. A uniform bound for products of translated link tilts

For \(t>0\) define
\[
   r=I_2(6t)/I_1(6t),\quad q_m=r^m,\quad
   \epsilon_m=\frac{1+q_m}{(1-q_m)^3}-1 .
\]
At \(t=0\) set \(r=q_m=\epsilon_m=0\) for positive \(m\). Here \(I_d(u)=\sum_{l\ge0}(u/2)^{2l+d}/(l!(l+d)!)\). For the probability density proportional to \(e^{u\operatorname{Re}z}\), the Fourier matrix at the irreducible of dimension \(d\) is \(\rho_d(u)\) times the identity with
\[
 \rho_d(u)=I_d(u)/I_1(u)=\prod_{k=1}^{d-1}r_k(u),\qquad
 r_k(u)=I_{k+1}(u)/I_k(u).
\]
Indeed the character at angle \(\theta\) is \(\sin(d\theta)/\sin\theta\). The class density is \(2\sin^2\theta/\pi\). Integrating the product of sines against \(e^{u\cos\theta}\) gives \(I_{d-1}-I_{d+1}=2d I_d/u\), by the exponential series in \(e^{\pm i\theta}\). Divide by dimension and the integral for the trivial character. At zero use continuity. A left or right translate, or inversion, preserves each Fourier operator norm.

For \(u>0\), \(r_k(u)\) is the mean of \(s\) under density proportional to \(e^{us}(1-s^2)^{k-1/2}\) on \([-1,1]\). This follows by integrating the even series and logarithmically differentiating the normalizer proportional to \(u^{-k}I_k(u)\). It increases in \(u\) since its derivative is the variance. It decreases in \(k\) because given \(|s|\) the mean is \(|s|\tanh(u|s|)\), an increasing function of \(|s|\), and increasing \(k\) reweights by the decreasing function \(1-|s|^2\). Integration of the derivative of \(e^{us}(1-s^2)^{k+1/2}\) gives \(u\mathbb E(1-s^2)=(2k+1)r_k\). Strict variance then gives
\[
 r_k(u)<\exp[-\operatorname{arsinh}((k+1/2)/u)],\quad
 0\le\rho_d(u)\le r^{d-1}\quad(0\le u\le6t).
\]
In particular \(r<e^{-\operatorname{arsinh}(1/(4t))}\le e^{-1/(6t)}\) for \(t\ge1\), by \(\operatorname{arsinh} x\ge x/\sqrt{1+x^2}\).

For a product of \(m\ge1\) independent translated tilts of arbitrary strengths at most \(6t\), including arbitrary fixed interleavings, Fourier matrices multiply and their norms are at most \(q_m^{d-1}\). Character orthogonality and completeness of the matrix coefficients give an absolutely uniformly convergent density series. Indeed the term in dimension \(d\) is bounded by \(d^2q_m^{d-1}\), using the trace norm bound in Fourier inversion. This series agrees with the continuous convolution density everywhere, by equality in the matrix coefficients and full support of Haar. The constant term is one, so the absolute error from Haar is at most \(\sum_{d\ge2}d^2 q_m^{d-1}=\epsilon_m\) everywhere.

### 3. A bridge law and the uniform kernel bound

Fix endpoints \(x_0=x,x_m=y\). Give the intermediate slices and the \(m\) temporal layers the probability density
\[
       \frac{\prod_{s=0}^{m-1}D(x_s,g_s x_{s+1})}{T^m(x,y)}
\]
relative to product Haar. With \(H=g_0\cdots g_{m-1}\) the density of \(H\) on \(A\) is exactly
\[
                h(H)=D^m(x,Hy)/T^m(x,y).                         \tag{1}
\]
For fixed \(g_s\), change every intermediate slice to \((g_0\cdots g_{s-1})x_s\). Each kernel is unchanged under the same action on both ends and all intermediate Haar measures are preserved. The resulting convolution is \(D^m(x,Hy)\). The reference product of the temporal layers pushes forward to Haar on \(A\).

Condition instead on all intermediate slices and all temporal links except the full column at one spatial vertex \(v\). Its \(m\) links have independent laws, each a translated tilt with strength at most \(6t\). A spatial edge incident to \(v\) contributes a real linear functional of a single unit quaternion or its conjugate with norm at most \(t\). Each site has six such incidences. Period two has two distinct positive links in the corresponding direction, and no spatial link is a loop. No term couples different temporal layers after the slices are fixed. Thus section 2 bounds the conditional density of \(H_v\) between \((1-\epsilon_m)_+\) and \(1+\epsilon_m\).

In any ordering of the sites the earlier products are measurable with respect to this conditioned complement. Mixing the bounds over that complement and using the chain rule gives the product bounds almost everywhere. Continuity of (1) and full support give them everywhere, in particular at the identity. We obtain for all endpoints
\[
 (1-\epsilon_m)_+^V\le\frac{D^m(x,y)}{T^m(x,y)}
                  \le(1+\epsilon_m)^V .                          \tag{2}
\]
No independence of the products on neighboring columns has been assumed. For small \(m\) the lower bound may vanish and the upper bound may be very large. The estimate uses the full column before multiplying over sites.

### 4. Consequences for the discarded spectrum

At fixed \(V,t\), set \(\lambda_0=\|T\|>0\). The kernel of \(D^m(I-P)\) is \(D^m-T^m\), whose absolute value by (2) is at most \(((1+\epsilon_m)^V-1)T^m\). Kernel domination gives the same norm comparison by testing on absolute values. Since \(D\) commutes with \(P\), taking \(m\)-th roots and passing to infinity gives
\[
       \|D(I-P)\|\le r\lambda_0,\qquad \|D\|=\lambda_0.            \tag{3}
\]
For the lower error use \(1-(1-\epsilon_m)_+^V\le (1+\epsilon_m)^V-1\), by convexity when \(\epsilon_m\le1\) and by the upper term alone otherwise. Here \((1+\epsilon_m)^V-1=O_V(r^m)\) and the case \(t=0\) is immediate.

More precisely let \(\sigma\) be a tensor product of irreducibles at the spatial vertices, of dimensions \(d_v\), and \(P_\sigma\) the projection to that representation type under site gauge transformations. For every set \(J\) of pairwise nonadjacent vertices,
\[
   \|D P_\sigma\|\le\lambda_0\prod_{v\in J}\rho_{d_v}(6t).         \tag{4}
\]
Condition as in section 3 leaving just the \(J\) columns free. There is no edge joining distinct selected vertices, so all their temporal links factor conditionally. The expectation of the character of \(H\) is bounded in absolute value by \((\prod_v d_v)\prod_{v\in J}\rho_{d_v}(6t)^m\), by the Fourier matrix estimates and monotonicity in the strength. The projection kernel for \(D^mP_\sigma\) integrates \(D^m(x,Hy)\) against the character with the dimension prefactor \(\prod_v d_v\) (inversion is immaterial for these real characters). Equation (1), domination and \(m\)-th roots remove the resulting fixed squared dimension. This proves (4) also if the representation type is absent. For example the common central sign at all sites acts trivially, excluding types with odd \(\sum_v(d_v-1)\). Selecting one nontrivial site in each nontrivial type recovers the norm bound of (3) by orthogonal decomposition.

### 5. What can be transferred to the physical problem

Integrating the diagonal in (2) and using positivity of the discarded part gives
\[
 0\le b_m:=\log Z_m^D-\log Z_m\le V\log(1+\epsilon_m).
\]
For \(K_m=2\log Z_m-\log Z_{2m}\) and the analogous \(K_m^D\) at the **same spatial size** it follows that
\[
 -V\log(1+\epsilon_{2m})\le K_m^D-K_m=2b_m-b_{2m}
                        \le 2V\log(1+\epsilon_m).
\]
In particular \(V\log(1+\epsilon_m)\le4Vq_m/(1-q_m)^3\). The pressure error per site of the \(m\times V\) torus is at most \(\log(1+\epsilon_m)/m\), independently of the spatial lengths. For \(t\sim a\log M\), \(a>0\), \(m=LM\) and \(V\le C M^b\) for fixed positive \(L,C,b\), the errors in the absolute log partition and cost are \(O(V e^{-m/(6t)})\), hence smaller than every inverse power of \(M\). The same conclusion applies separately on \(C_m\) and \(C_{2m}\) in the pure cube test of YM-R170. To carry an inequality at an exact threshold between kernels one must include the indicated error or have a strict margin.

For a spatial center seam character let \(Q_e\) be the corresponding orthogonal projection as in YM-R171. It commutes with \(P\) and \(D\). Thus
\[
  0\le\operatorname{Tr}(D^m Q_e)-\operatorname{Tr}(T^m Q_e)
      \le Z_m^D-Z_m .
\]
This is an absolute correction. It need not be small relative to the sector trace. At each fixed spatial box the top eigenvalue of \(T\) is simple. Indeed for a real top eigenvector taking the absolute value strictly increases the quadratic form if both signs occur on sets of positive measure, by the strictly positive kernel. A nonnegative top eigenvector has a strictly positive continuous representative after applying \(T/\lambda_0\). This rules out an orthogonal second real top eigenvector. The center flips preserve positivity and hence fix this vector. By compactness \(\|T Q_e\|<\lambda_0\) for any nontrivial center character. This last strict inequality gives no rate through growing boxes.

## Not done / not checked

GAP: (3) and (4) concern only representations of the local **site gauge group**. Spatial center seam flips are different operators. They act even on the invariant subspace where every \(d_v=1\), and (4) there gives only \(\lambda_0\). Removing the projector gives a useful full-space problem with the same leading eigenvalue and an explicitly negligible trace error on the indicated trajectories. The required bound on the physical invariant spectrum and the mass gap are open.

## Resume here

Seek a physical bound for the temporal-gauge kernel using its independent crossing interactions. To avoid paying a trace error at every short step, check whether only a few selected adjacent transitions can be unprojected while preserving the required observable marginals exactly.
