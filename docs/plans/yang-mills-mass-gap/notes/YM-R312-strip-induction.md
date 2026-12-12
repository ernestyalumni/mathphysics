# YM-R312 | Straight strips and larger patches for the signed seam estimate

## Result

Use the ordinary fundamental \(SU(2)\) Wilson geometry and the interpolated heat joins of YM-R292 and YM-R310. Write \(m=2r,\ n=4r,\ V=n^3,\ h=e^{-12s}\), and
\[
       A_s=e^{-sH/2}T_t^r e^{-sH/2},\qquad
       K(s)=2\log{\rm Tr}\,A_s^2-\log{\rm Tr}\,A_s^4 .
\]
Here \(H=-\sum_e\Delta_e\) is the free spatial link Hamiltonian with unit round metrics and \(T_t\) is the projected Wilson step. For each **fixed** \(0<a<1/3\), assume
\[
                  r\ge 8t^a,\qquad t\text{ sufficiently large}.
\]
The period need not be a multiple of any chosen patch size. At \(0<h\le h_0\) for a sufficiently small absolute \(h_0\), \(0\le p\le h\), and with \(x_1,x_2,y_1,y_2\) the four distinct endpoint fields at the varying join, the proposed bounds are
\[
 \boxed{\begin{aligned}
 \left|\mathbb E_p[(p_f(x_1)-p_f(x_2))(p_{f'}(y_1)-p_{f'}(y_2))]\right|
          &\le C_a t^{-2-2a}(\log t)^2,\\
       0\le K(s)&\le C_a\frac{Vh}{t^2}
                       \left(t^{-2a}(\log t)^2+t^2 h^{1/4}\right).
 \end{aligned}}                                                      \tag{1}
\]
The two spatial plaquettes \(f,f'\) may differ. At \(t\asymp\log M,\ m=LM\) with fixed positive multiplier and integral periods, \(K(s)\to0\) uniformly on \(Vh/t^2\le t^{2/3-\delta}\) for each fixed \(\delta>0\). This gives every gain strictly below the fourth power of \(t^{1/6}\). There is no endpoint assertion at \(a=1/3\).

The proof uses an induction over a finite list of exponents. At each one we estimate the holonomy around any straight rectangle of width one. This controls the cost of an ordered gauge at the next exponent. A replicated spatial event gives a pressure bound on the complementary projected curvature. A finite matrix expansion then removes the leading errors in the local integration by parts.

## Labels

**conjectured**. New paper argument for independent review. The conventions, finite reflection construction and degree-four heat coefficient are from YM-R292. The local versus paired error separation follows YM-R310. The larger-scale argument does not assume uniform face moments at growing depth from those notes. Section 2 establishes the weaker logarithmic estimate it uses. No numerical measurements or formal replay.

## Evidence

### 1. Law and scales

Take probability Haar on every ordinary link. Use the unit quaternion convention, \(p_f=1-\operatorname{Re}U_f=|U_f-1|^2/2\). The ordinary action is a sum over steps with full electric costs and the two incident magnetic half costs at each step. Let \(B(w)\) be the free spatial link heat kernel at time \(-(\log w)/12\), averaged over site rotations on one field. Set \(B(0)=1\). The interpolation is
\[
 \begin{split}
 W_p(x,y)&=B(p)(x_1,y_1)B(p)(x_2,y_2)
                     B(h-p)(x_1,y_2)B(h-p)(x_2,y_1),\\
 {\cal Z}(p)&={\rm Tr}[(T_t^r\otimes T_t^r)W_p
                               (T_t^r\otimes T_t^r)W_h].
 \end{split}
\]
Use \(\mathbb E_p\) in this normalized integral with all ordinary link variables restored. There are four open arms. The two heat joins are at their ends. There is no identification of spatial links across a heat join. Site-spin integrations defining each heat factor are independent integrations at fixed ordinary fields. Write \(\Omega\) for the unnormalized density with these integrations performed.

The one-link heat kernel and its first two derivatives are uniformly bounded in this range and the kernel is uniformly close to one if \(h_0\) is small. These facts follow from the heat expansion in YM-R281 Section 3. We take the kernel between \(1/2\) and 2 and impose one further smallness requirement in Section 8. Constants may depend on \(a\), the finite list of intermediate exponents, and on each stated fixed moment order. All are uniform in \(r,t,p,h\) under the hypotheses and in the indicated patch positions and depths. Denote a probability \(L^q\) norm by \(\|\cdot\|_q\), always at a fixed finite \(q\ge2\) unless stated otherwise. Put \(L=\log t\) within the proof, independently of the physical multiplier in the Result.

Choose
\[
            0=a_0<a_1<\cdots<a_j=a,\qquad
                5a_i-2a_{i-1}<1 \quad(1\le i\le j).                \tag{2}
\]
Such a finite list exists since iteration of \(x\mapsto(1+2x)/5\) from zero increases to \(1/3\). For example take successive midpoints between \(x\) and \((1+2x)/5\) until the target can be used directly. Set \(R_0=1\). At a positive exponent \(b=a_i\), let
\[
           N=2\left\lfloor\frac{n}{2t^b}\right\rfloor,\qquad
           R=R_i=\lfloor n/N\rfloor .
                                                                    \tag{3}
\]
Thus \(N\) is even, \(NR\le n,\ n-NR<N\), and \(\lfloor t^b\rfloor\le R\le 2t^b\). In particular \(r\ge4R\). These choices may differ at successive exponents. The number of spatial sites outside the \(N^3\) tiled blocks of side \(R\) cells, counting disjoint half-open spatial cells, is at most \(3V/R\).

The induction claim at a positive exponent is that every straight rectangle \(\mathcal R\) of width one and length \(1\le l\le R/20\) lying in any ordinary arm obeys
\[
                \big\|\sqrt t\,|U_{\partial\mathcal R}-1|\big\|_q
                            \le C_q\sqrt{R L}.                      \tag{4}
\]
Both coordinate directions are arbitrary and either may be ordinary time. Here \(U_{\partial\mathcal R}\) denotes the ordered boundary product. The bound is invariant under inversion and change of starting vertex. At the initial scale \(R_0=1\) we use (4) just for unit plaquettes, by Section 2.

At a given induction step write \(R_-=R_{i-1}\). Define the link error and its row-sum scale by
\[
          \eta=\frac{R\sqrt L}{\sqrt{t R_-}},\qquad \theta=R\eta .
\]
For some \(\sigma>0\), common to the finite list after decreasing it as needed,
\[
             \theta\le t^{-\sigma},\qquad
             \sqrt{tR}\,\eta^2\le t^{-\sigma},\qquad
             R^3/t\le t^{-\sigma}.                                \tag{5}
\]
Indeed for \(b_-=a_{i-1}\) the exponent of \(t\) in the second bound before the logarithm is \((5b-2b_- -1)/2<0\). The first exponent is \((4b-b_- -1)/2\), strictly smaller since \(b>b_-\). The last uses \(b<1/3\). All fixed logarithmic powers can be absorbed by a further decrease of \(\sigma\).

### 2. Arbitrary depths and the spatial repetition of an event

Let \(\lambda=\|T_t\|_{\rm op}\) at the original spatial geometry and \(U_r=\langle1,T_t^r1\rangle\). The shifted kernel lies between zero and one and has nonnegative spectrum by the temporal exponential tensor series and commuting gauge projection. Thus \(0<\lambda\le1\). A nonnegative leading eigenvector of unit second norm satisfies \(\|\phi\|_\infty\le1/\lambda\) and \(\int\phi\ge\lambda\). Consequently
\[
                   U_r\ge\lambda^{r+2},\qquad
                     -\log\lambda\le C V L .                       \tag{6}
\]
For the latter inequality restrict the \(7V\) links of one step in \(\langle1,T_t1\rangle\) to identity balls of radius \(t^{-1/2}\). Each has Haar mass at least \(ct^{-3/2}\) and every scaled face price there is bounded.

For any one step of any arm, write \(L_j\) for its full electric and two magnetic half costs. The exponential moment with parameter \(t/2\) satisfies
\[
                \log\mathbb E_p e^{t L_j/2}\le C V L .             \tag{7}
\]
Indeed removing the bounded number of joins from a ratio costs at most \(e^{CV}\). The three other arms cancel and the numerator on this arm is bounded by \(\lambda^{r-1}\|T_{t/2}\|_{\rm op}\le\lambda^{r-1}\). Use (6) for the denominator. Apply the spatial cell comparison of YM-R292 (16) to this **one** step. It assigns one quarter of each of six magnetic faces at each end of the step and one quarter of each of twelve electric edge prices to a spatial cube. A specified price gets coefficient at least \(1/4\) in some cube. The comparison on that cube with parameter \(1/2\) costs at most \(1/V\) of (7). Hence
\[
             \mathbb E_p e^{t p_f/8}\le e^{CL},\qquad
                  \|\sqrt t\,|U_f-1|\|_q\le C_q\sqrt L             \tag{8}
\]
at every depth. The second inequality follows by integrating the tail \(\min(1,\exp(CL-v/8))\) for \(t p_f\). The positivity proof of the spatial comparison uses only the positions of selected ordinary steps and applies in the interior as well as at the ends.

We also need a different spatial inequality, for an arbitrary indicator supported within \(R\) consecutive spatial slabs, including their two bounding planes. In the slicing direction the full unmarked slab operator \(S\) is positive semidefinite and Hilbert–Schmidt on the plane state. Include the site spins of every heat join in that state, together with the ordinary transverse links of all arms. As in YM-R292 Section 5, with crossing links set to identity the crossing kernels are tensor products of the positive exponential kernels and the heat kernels on the spins. Restoring the crossing links integrates the commuting site projection, acting on both spins if a field is in two heat factors. The other factors give identical internal half weights on the two planes. Thus the unmarked integral is \({\rm Tr}\,S^n\). The transfer can be read in either direction by reflection, inverting the reflected spatial links. In particular a crossing heat kernel of the form \(k_\tau(g_i,x_e g_j y_e^{-1})\) is unchanged by interchanging the endpoints and inverting both crossing links, by bi-invariance and symmetry.

Insert the indicator in \(R\) slabs, obtaining a bounded integral operator \(A\) for that part with the same half weights. The adjoint corresponds to the reflected indicator. For the even \(N\) from (3),
\[
       |{\rm Tr}(A S^{n-R})|^N
         \le({\rm Tr}\,S^n)^{N-1}
                  {\rm Tr}\big[(A^*A)^{N/2} S^{n-NR}\big].         \tag{9}
\]
In an orthonormal eigenbasis of \(S\) with eigenvalues \(s_i\ge0\), use scalar Hölder on
\[
             \sum_i |A_{ii}|\,s_i^{(n-NR)/N}
                                    (s_i^n)^{(N-1)/N}.
\]
The diagonal of \((A^*A)^{N/2}\) is at least
\(\|A e_i\|^N\ge |A_{ii}|^N\) by the scalar convex power in its spectral measure. This proves (9). When \(n=NR\), the last power of \(S\) is identity. The Schatten expressions are finite, for instance the marked kernels are bounded at every fixed field geometry.

For an event \(E\) on a patch in \(R\) cells in each spatial direction, divide (9) by the unmarked trace to the power \(N\). Repeat in the other two directions, each time treating the entire previous product of indicators as one mark. They still occupy the specified \(R\) slabs in the new direction. This gives
\[
                 \Pr_p(E)^{N^3}\le\Pr_p(E_{\rm tile}) .           \tag{10}
\]
The right side requires all \(N^3\) reflected copies, with adjacent copies sharing boundary planes. The \(n-NR\) unused slabs in each direction are genuinely unmarked, with the same lengths and weights as in the original partition function. There is no pressure comparison between two different spatial periods. This fact is important because an error incurred in the first spatial repetition would not be divided by the other two repetition counts.

### 3. Patch gauges and a good event from the preceding strips

Take \(R+1\) spatial sites per coordinate and \(R+1\) consecutive depth planes in one arm. If the patch meets a physical end put that end at depth zero and read inwards. Otherwise call it an interior patch. Use the bottom and top magnetic half weights and all other face weights one, writing \(|\cdot|_w\) for the resulting norm. A patch link variation is allowed unless the link is tangent to a lateral face or the top, or tangent to the bottom in the interior case. The curl \(d\) of these allowed link fields has weighted range projection \(\Pi\). Put \(P=I-\Pi\). Thus the actual incident prices at each allowed link have exactly the stated weights. At an artificial bottom the magnetic faces there do not enter the derivative.

Transport along an ordered monotone tree from a corner of the top spatial plane, first moving in the three spatial directions in order and then down the temporal column. Use the positive orientation in each ordered direction and invert temporal links as needed. The path product to \(v\) is \(g_v\). Write
\[
 \widehat U_e=g_v U_e g_w^{-1}\quad(e=(v,w)),\qquad
 X_f=\sqrt t\,{\rm Im}(g_v U_f g_v^{-1}),\qquad
 a_e=\sqrt t\,{\rm Im}\widehat U_e,\qquad U=P X .
\]
The residual \(U\) without a holonomy subscript is a colored face array. The temporal hatted links are identity. With time links and top spatial links fixed, these rotations leave the conditional reference on all other spatial links product Haar.

The preceding induction level implies
\[
             \|\widehat U_e-1\|_q\le C_q\eta
                      \quad\text{for every patch link}.            \tag{11}
\]
To see this, append the link to the path to its tail and move it past each later straight segment of the ordered path. Each such move costs the distance to identity of a rectangular holonomy of width one and length at most \(R\), by cancellation of the two paths and bi-invariance. There are at most three such later segments. Split every rectangle into at most \(C R/R_-\) consecutive rectangles of length at most \(\lfloor R_-/20\rfloor\) if \(R_->1\), or into unit plaquettes at the initial step. Interior edges cancel after suitable conjugations of the shorter holonomies. For positive previous exponent \(R_-\to\infty\), so the floor costs only an absolute factor. Use (4) at that scale and the triangle inequality. Reflected patches use their own ordered coordinates and the same argument.

For a small fixed \(\varepsilon>0\) take the event
\[
              \mathcal A=\{\max_e|\widehat U_e-1|
                                               \le\varepsilon/R\}.
\]
Its complement has probability \(O_B(t^{-B})\) for every fixed \(B>0\) by (11), the \(O(R^4)\) links, (5) and arbitrarily high fixed moment orders. The purpose of the next two sections is to prove
\[
                  \Pr_p(\mathcal A,\ |U|_w^2\ge y)
                               \le \exp(C R^3 L-y/8),\qquad y\ge0.   \tag{12}
\]

### 4. The needed bulk determinant on a patch

Use \(c_0=(2\pi)^{3/2}/(2\pi^2)\),
\[
 \eta_{\rm sp}(\xi)=\sum_{j=1}^3|e^{i\xi_j}-1|^2,\qquad
 \omega(v)=2\operatorname{arsinh}(\sqrt v/2),\qquad
 {\cal D}=3\int\omega(\eta_{\rm sp}(\xi))\,\frac{d^3\xi}{(2\pi)^3},
 \quad b_t=3\log(c_0t^{-3/2})-{\cal D}.
\]
The integral is on the spatial frequency torus. We will use
\[
                       V^{-1}\log\lambda\ge b_t-C/R .              \tag{13}
\]
Here is the change from the Gaussian trial of YM-R292 Section 1. Take an arbitrary open arm length \(k\ge R\) at the specified spatial size, fix temporal gauge and use the stereographic coordinates
\[
        x=\left(\frac{1-|z|^2/4}{1+|z|^2/4},
                    \frac{z}{1+|z|^2/4}\right),\qquad z=b/\sqrt t .
\]
The Haar density in \(b\) is
\((2\pi^2)^{-1}t^{-3/2}(1+|b|^2/(4t))^{-3}\).
Use the centered Gaussian trial on all spatial link components with precision
\[
           D_{\rm time}^*D_{\rm time}
                +d_{\rm sp}^*W d_{\rm sp}+R^{-2}I,
\]
where the time differences have no wrap and \(W\) halves the two endpoint magnetic weights. Each coordinate variance is at most \(CR\). Indeed average a temporal value from \(R\) consecutive positions containing it, and use the sum of intervening differences and Cauchy to bound its square by \(2R^{-1}\sum b_j^2+2R\sum (b_{j+1}-b_j)^2\).

The scaled price of each face has its quadratic linear-curl term, a homogeneous cubic term divided by \(\sqrt t\), and a remainder bounded by \(C(\sum|b_e|)^4/t\). This follows by Taylor expansion near zero and boundedness of the unscaled price outside a fixed neighborhood, since there the fourth power dominates also the lower Taylor terms. Temporal links fixed at identity have zero coordinate. The cubic term has zero Gaussian expectation by simultaneous sign reversal. The expected absolute remainder costs \(O(R^2/t)\) per face. The extra Haar log factor costs \(O(R/t)\) per link.

Jensen on the ratio of the Wilson density to the trial density now gives
\[
 \log U_k\ge 3V(k+1)\log(c_0t^{-3/2})-\tfrac12\log\det K
                                         -CV(k+1) R^2/t
\]
with the displayed precision \(K\), dropping the favorable trial mass term. Add the temporal wrap and the two missing half weights for an upper bound on its log determinant. Per color the spatial symbol has eigenvalues \(0,\eta_{\rm sp},\eta_{\rm sp}\) before the mass. With potential \(v>0\) the time determinant at period \(k+1\) is \(4\sinh^2((k+1)\omega(v)/2)\le e^{(k+1)\omega(v)}\), by factoring the cyclic Fourier product. Also \(\omega(v+R^{-2})\le\omega(v)+R^{-1}\) and the spatial function without mass is Lipschitz. Therefore
\((2V(k+1))^{-1}\log\det K\le{\cal D}+C/R+C/n\).
Use \(U_k\le\lambda^k\), take \(k\to\infty\) at the given spatial size, and use \(R^3\le t,\ n\ge R\) to prove (13).

For the patch itself fix all temporal links and all spatial links except the following ones. Vary the spatial links at depths \(1,\ldots,R-1\) which are not tangent to a lateral side. There are
\[
                      D_*=9R(R-1)^3
\]
real components. Let \(\widetilde d\) be the linear curl on just these coordinates. It is injective, because temporal differences determine the variations from the fixed top value. Its range is contained in that of \(d\). Write \(\widetilde\Pi\) for its weighted range projection and \(\widetilde K=\widetilde d^*w\widetilde d\) in ordinary coordinates. We need
\[
 \|\widetilde K^{-1}\|\le C R^2,\qquad
 {\rm Tr}\,\widetilde K^{-1}\le C R D_*,\qquad
               \tfrac12\log\det\widetilde K\ge R^4{\cal D}-C R^3.  \tag{14}
\]
The first two bounds follow from the time difference form alone. Summing from the fixed top bounds the squared value at any depth by \(R\) times that column's difference energy. This bounds every inverse diagonal by \(R\) and the whole inverse norm by \(R^2\).

For the last bound use periodic space on \(R\) sites in each direction and the temporal difference with **both** endpoints fixed. The patch matrix is its principal compression to the chosen spatial links. Indeed identify opposite faces of the spatial patch, assigning zero to missing tangential variations on those faces. Every spatial square with a nonzero variation has its transverse coordinate strictly between zero and \(R\) and occurs exactly once. The same identification gives all time differences for the retained columns. The number of omitted real variables is \(O(R^3)\). The full precision has bounded operator norm, so its Schur complement on omitted variables has determinant at most \(C^{O(R^3)}\).

For one time column the full determinant on \(R-1\) free levels at spatial eigenvalue \(v\ge0\) is
\(\sinh(R\omega(v))/\sinh(\omega(v))\), with value \(R\) at zero, by the three-term determinant recurrence. It is at least \(e^{(R-1)\omega(v)}\) by the finite geometric sum. Counting the transverse polarizations and colors and using the spatial Lipschitz Riemann bound gives (14). The magnetic half weights on the two time ends make no contribution to these variations.

### 5. An injective nonlinear coordinate map and the replicated tail

On \(\mathcal A\) use \(a_e=\sqrt t\,{\rm Im}\widehat U_e\) as coordinates on the positive real hemisphere on every varied link. Top and temporal links, hence all frames, are fixed in these variations. For each fixed exterior consider
\[
    y=(\widetilde d^*w\widetilde d)^{-1}\widetilde d^*w X(a),
                       \qquad \widetilde d y=\widetilde\Pi X(a).
\]
The map is between Euclidean spaces of dimension \(D_*\). In the scaled coordinates write \(DX=\widetilde d+E\), and \(Q=\widetilde K^{-1}\widetilde d^*w\). We show
\[
      \|QE\|\le1/2,\qquad |\log|\det(I+QE)||\le C R^3              \tag{15}
\]
on the chart for \(\varepsilon\) sufficiently small.

Write \(\zeta=\varepsilon/R\). Each face row depends on at most four link factors and each link occurs in at most six faces. On the chart \(\widehat U_e=(\sqrt{1-|a_e|^2/t},a_e/\sqrt t)\). Its inverse has the opposite imaginary part. The imaginary part of a product has the oriented linear sum followed at degree two by signed cross products of two imaginary inputs. A Taylor expansion of its derivative therefore gives
\[
             E=E_1+E_2,\quad
       \|E_1\|\le C\zeta,\quad \|E_2\|\le C\zeta^2 ,
\]
where every three-by-three color block of \(E_1\) is skew-symmetric. This includes terms containing a fixed neighboring link. The remaining factors and their derivatives on the chart have uniform Taylor bounds. Temporal factors are identity. The bounded row and column degrees give the asserted operator bounds. Since \(Q\) acts separately and identically on the three colors, \({\rm Tr}(QE_1)=0\).

By (14), \(\|Q\|\le CR,\ \|Q\|_{\rm HS}^2\le CRD_*\), using \(w^2\le w\). Thus \(\|QE\|\le C\varepsilon\), \(|{\rm Tr}(QE)|\le C D_* R\zeta^2\), and \(\|QE\|_{\rm HS}^2\le C D_*R\zeta^2\). The absolute sum of the log determinant series from order two onwards is at most \(C\|QE\|_{\rm HS}^2\) when the first norm is at most \(1/2\), by the Hilbert–Schmidt trace bound. This proves (15). The chart restriction on each varied link is an ordinary centered ball in its imaginary coordinate, so the full restriction is convex if it is nonempty. The first estimate in (15) makes \(a\mapsto y\) an injective perturbation of the identity there by integrating its derivative along segments.

The Haar Jacobian relative to
\((2\pi^2)^{-D_*/3}t^{-D_*/2}\,da\)
is \(\prod_e(1-|a_e|^2/t)^{-1/2}\), at most \(e^{C D_*\zeta^2}\) on this chart. Applying (15), then enlarging the image in \(y\) to all of its Euclidean space, gives at fixed exterior
\[
 \begin{split}
   \int_{\mathcal A} e^{-|\widetilde\Pi X|_w^2/2}
                          \prod_{\rm varied} dU_e
    &\le e^{C R^3}(c_0 t^{-3/2})^{D_*/3}(\det\widetilde K)^{-1/2}\\
    &\le \exp(R^4 b_t+C R^3 L).                                   \tag{16}
 \end{split}
\]
This Jacobian concerns the nonlinear projected curvature itself. No bound on a displacement of a new configuration outside the chart is needed.

Apply (10) to \(E=\mathcal A\cap\{|U|_w^2\ge y_0\}\). For the tiled event, index the copies by \(B\). Denote by \(\mathcal I_B\) the faces touching a varied link in block \(B\). Such a face is not shared by another block, since a face on a common lateral plane has all of its tangential variations zero. The other faces occur at most four times, counting both transverse spatial directions of an electric face. A magnetic face has its actual time weight in the selected interval of \(R\) steps. Thus for the whole selected interval in the one arm,
\[
 \begin{split}
 t S_{\rm interval}
   &\ge \tfrac12\sum_B\left(
       |{\bf1}_{\mathcal I_B}X_B|_w^2+
                     \tfrac14|{\bf1}_{\mathcal I_B^c}X_B|_w^2\right)\\
   &\ge \tfrac12\sum_B\left(
       |\widetilde\Pi X_B|_w^2+\tfrac14|P X_B|_w^2\right).           \tag{17}
 \end{split}
\]
Use \(|X_f|^2\le 2t p_f\) for the first step. For the second, the range of \(\widetilde\Pi\) is supported on \(\mathcal I_B\) and orthogonal to the range of \(P\). In particular none of the shared faces is charged at full multiplicity. Reflection merely changes the block coordinates used for these estimates.

Remove the joins at cost \(e^{CV}\) and cancel the other arms. For either remaining prefix or suffix of length \(k\ge0\), \(\|T_t^k1\|_\infty\le\lambda^{k-1}\), since \(\|T_t\|_{2\to\infty}\le1\), with \(k=0\) covered by \(\lambda\le1\). Dividing by \(U_r\) in (6), their total cost is at most \(\lambda^{-R-4}\). Fix the exterior of the varied spatial sets in the interval. All integrations in (16) are on disjoint variables, with the common lateral planes, temporal links and top planes fixed. In particular the frame for one block does not use a varied variable from another. On the tiled event the second projection in (17) costs at least \(y_0/8\) per block in the exponent. The remaining exterior reference measure has mass one. We obtain
\[
   \log\Pr_p(E_{\rm tile})
      \le C V-(R+4)\log\lambda
                +N^3(R^4 b_t+C R^3 L-y_0/8).
\]
By (13) the cost of the missing cells in this comparison is bounded by
\((V-N^3 R^3)R|b_t|\le C V L\), and the four extra time steps also cost \(O(VL)\) by (6). Using \(V/N^3\le(R+1)^3\) and (10) proves (12). All unused slabs were retained in the spatial reflection argument and their nonnegative action was dropped only inside the selected ordinary interval in (17).

Integrating (12) and using the arbitrary-power complement bound after (11) gives
\[
                  \big\||U|_w\big\|_q\le C_q R^{3/2}\sqrt L .        \tag{18}
\]
On the complement \(|U|_w\le |X|_w\le C R^2\sqrt t\) deterministically. This proves (18) for every fixed finite moment order.

### 6. Local projection estimates

Call the lateral sides and the top artificial, and also the bottom in an interior patch. Let the outer central region consist of faces with distance at least \(R/8\) from every artificial boundary. Use the inner central region with margin \(R/4\). There is no margin from the physical end. Fixed rounding of these margins is harmless for large \(R\).

For a scalar face and color coordinate \(i\) put \(h_i=\Pi(\delta_i/w_i)\) and \(b_{ij}=h_i(j)=\langle h_i,h_j\rangle_w\). Use the analogous direct sum on distinct patches. For distances between patch cells use the sup norm of their midpoints in patch coordinates. There are deterministic allowed link potentials \(z_i\) such that
\[
 \begin{split}
 d z_i&=h_i,\qquad
       |z_i(e)|\le C(1+{\rm dist}(i,e))^{-3},\\
  \sum_j |b_{ij}|&\le C\log(2R),\qquad
             \|b\|_{\rm op}\le2 .                                  \tag{19}
 \end{split}
\]
In particular each \(z_i\) has coordinate sum of absolute values \(O(R)\), and its absolute sum on **any** one of the ordered paths is \(O(1)\), since each of at most four straight segments has this last bound.

Here are details of the kernel assertions. Use the signed reflection construction of YM-R292 Section 6, with negative ordinary reflection across every artificial side and positive ordinary reflection at the physical bottom if present. The side lengths of the reflected torus are \(2R\) in space, \(2R\) in time for an interior patch and \(4R\) in time for a physical bottom. A cochain acquires the orientation sign on reflection, in addition to the indicated sign. Thus tangential coordinates vanish at artificial sides and normal intervals occur in reflected pairs. The nonzero face orbits all have the generic size except that bottom tangential faces at a positive reflection have half that size. In particular the squared norm of extension on the allowed curl subspace is a common factor times the weighted patch norm. Incidence commutes with these reflections. Averaging a preimage of an invariant torus curl gives an invariant link preimage. This identifies the restriction of the torus projection with \(\Pi\), using zero output for a coordinate forced to vanish. For the other indices extend \(\delta_i/w_i\) by the reflections, giving at most 32 images with coefficients bounded by two. The distance to any image from a cell in the patch is at least its direct distance up to an absolute additive constant, by folding each coordinate interval.

On the torus take the link potential \(d_T^*\Lambda^{-1}\) applied to this extended input, with \(d_T\) the ordinary link curl and \(\Lambda\) the positive scalar nearest-neighbor Laplacian acting componentwise on faces. Use zero inverse at the constant mode. Its curl is the orthogonal curl projection by exterior multiplication in Fourier variables. The restriction of the potential supplies \(z_i\). The ordinary operator norm statement in (19) follows from \(b=w^{-1/2}\Pi_{\rm orth}w^{-1/2}\) in orthonormalized coordinates. The second difference of the scalar Green kernel has first norm \(O(\log(2R))\) by the argument below, giving the row sum.

For completeness let \(p_v\) be the heat probability kernel of \(\Lambda\). Up to \(v=R^2\), \(\|p_v\|_\infty\le C(1+v)^{-2}\) by summing its Fourier multipliers. For each coordinate difference,
\[
 \|\nabla p_v\|_1\le C(1+v)^{-1/2},\qquad
 \|\nabla^2 p_v\|_1\le C(1+v)^{-1}.
\]
Indeed the walk before periodization has independent forward and backward Poisson counts of mean \(v\). Shifting one forward count multiplies its law by that count divided by \(v\). Cauchy gives \(v^{-1/2}\) for the first difference when \(v\ge1\), and the trivial first norm bound two suffices below one. Split the convolution in time to get the second estimate. For \(v\ge R^2\) these derivative estimates gain \(C e^{-c v/R^2}\) by splitting off the centered half-time kernel, whose first norm has this bound by the sum of nonconstant Fourier multipliers. Thus integrating the second estimate gives the required first norm.

For the pointwise first difference bound, at \(1\le v\le R^2\) the same Poisson representation gives for every fixed \(k\)
\[
 \sum_{|x|\ge d}p_v(x)\le C_k(1+d/\sqrt v)^{-k},\qquad
 \sum_{|x|\ge d}|\nabla p_v(x)|\le
                        C_k v^{-1/2}(1+d/\sqrt v)^{-k}.
\]
Use the even moments of the unwrapped walk of order \(2k\), bounded by \(C_k v^k\) from the power series of \(\exp(2v(\cosh z-1))\), and Cauchy with the centered Poisson multiplier for the second assertion. Below time one the same estimates hold with \(v\) replaced by one, using the bounded moments of the walk and its translate. Convolve a first difference at half time and a heat kernel at half time. For an output at distance \(d\) at least one argument has distance at least \(d/2\). Use the preceding tail estimates and the supremum bounds \(C(1+v)^{-2}\) and \(C(1+v)^{-5/2}\), the latter by a further convolution. This gives
\[
 |\nabla p_v(x)|\le C_k(1+v)^{-5/2}
                                (1+d/\sqrt{1+v})^{-k}.
\]
For \(v\ge R^2\) use the uniform Fourier bound \(C R^{-5}e^{-c v/R^2}\) for a first difference. Time integration with \(k>3\) proves the first line of (19).

To localize (18), write \(X=d_B a+\xi\) using the unrestricted patch curl \(d_B\). Expanding a face product and applying (11) at twice the required moment order yields
\[
                         \sup_i\|\xi_i\|_q\le C_q\sqrt t\,\eta^2 .
\]
Put \(V_0=P d_B a\). It is closed and orthogonal to the allowed curls. Reflect across the physical bottom if present, with the ordinary cochain signs. The magnetic half weight there is exactly what is needed for the ordinary adjoint equation after reflection. In the interior no reflection is needed. Each component of \(V_0\) is harmonic away from the artificial boundaries because the exterior Laplacian on two-forms is the componentwise ordinary Laplacian. The interior estimate of YM-R292 Section 8 or YM-R310 (14) gives \(|(V_0)_i|\le C R^{-2}|V_0|_w\) on the outer central region. It follows also by three iterations of the cutoff first-difference estimate on nested harmonic boxes and Fourier inversion with reciprocal weight \((1+R^2\sum_j|e^{ik_j}-1|^2)^{-3}\), whose integral is \(O(R^{-4})\).

Since \(\||\xi|_w\|_q\le C_q R^2\sqrt t\,\eta^2\), (18), (19) and the second estimate of (5) now give
\[
      \sup_{i\ {\rm outer\ central}}\|U_i\|_q
               \le C_q\left(R^{-1/2}\sqrt L+
                            \sqrt t\,\eta^2\log(2R)\right)
               \le C'_q R^{-1/2}\sqrt L .                          \tag{20}
\]
This estimate does not require a pointwise bound near an artificial side.

### 7. The transported variation and its local coefficients

For the potential \(z_i\) in (19), let \(\mathcal L_i\) be \(t^{-1/2}\) times the sum of left variations at the allowed links, with coefficient \(z_i(e)\) in the frame \(g_v\) at the tail. That is, a basis color \(\alpha\) acts at \(e=(v,w)\) by the infinitesimal left multiplier \(g_v^{-1}\alpha g_v\). The path to \(v\) omits \(e\), so every summand has zero Haar divergence. Define the symmetric entrywise nonnegative matrix
\[
                  K_{ij}^{\rm loc}=(1+{\rm dist}(i,j))^{-3}
\]
on the colored face coordinates. Its powers below are ordinary matrix powers with \(K_{\rm loc}^0=I\). Its row and column sums are \(O(R)\).

The exact identity for the ordinary part of the score has the following form,
\[
   -\mathcal L_i\log\Omega
            =\big[(I+A)X-U\big]_i+\sum_J B_{iJ}.                  \tag{21}
\]
The terms \(B_{iJ}\) come from single incident heat factors, with at most two such \(J\) at an endpoint and none for a fully interior patch. All entries of \(A\) use only ordinary variables of this patch. For all indices in it,
\[
 \begin{split}
        \|A_{ij}\|_q&\le C_q\eta(K_{\rm loc})_{ij},\\
        |\mathcal L_l A_{ij}|&\le C t^{-1/2}(K_{\rm loc})_{ij},
       \qquad
        |\mathcal L_k\mathcal L_l A_{ij}|
                          \le C t^{-1}(K_{\rm loc})_{ij},\\
        \|\mathcal L_i X_j-b_{ij}\|_q&\le C_q\eta,\qquad
        \|\mathcal L_i U_j\|_q\le C_q\eta\log(2R).                  \tag{22}
 \end{split}
\]

For (21), differentiating a real plaquette trace inserts the imaginary color with the incidence sign. Move the insertion cyclically to the base of the face. In the transported frame the result for the derivative of the price times \(\sqrt t\) is the pairing with \(X_f\) of that color rotated by the adjoint of a product of at most four hatted links, including the appropriate inverses. This is exact since \(\operatorname{Re}(\alpha q)=-\alpha\cdot\operatorname{Im}q\). The unrotated parts give \(\langle X,h_i\rangle_w=(\Pi X)_i=X_i-U_i\). The differences of rotations from identity, including the face weights and the coefficients \(z_i\), give \(A\). Thus (11) and (19) give the first bound. There is no variation of a price from a change of its conjugating frame.

Here are the details for the derivative sizes. For any ordered path, the sum of \(|z_l(e)|\) on it is bounded by (19). Thus \(|\mathcal L_l g_v|\le C/\sqrt t\). For a second variation the terms with two differentiated link factors cost at most \(C/t\) by the product of the two absolute path sums. When the second variation differentiates the first direction at one link, that direction contains a conjugation by the path to its tail, with first derivative bounded by \(C/\sqrt t\) by the same argument. Summing the original coefficients along the path gives again \(C/t\). This proves uniform first and second bounds on all transported links and their products of bounded length. The deterministic \(z_i\) coefficients are unchanged. The row of face incidences uses only links at bounded distance from that face, giving the next two bounds in (22).

For \(\mathcal L_i X_j\) the direct insertion differs from \(h_i(j)=b_{ij}\) by \(O_{L^q}(\eta)\) by (11), with only the nearby links entering. Derivatives of the conjugating frame introduce a commutator with the face, bounded in \(L^q\) by \(C_q\sqrt L/\sqrt t\) by (8) and the path bound. This is at most \(C_q\eta\). Finally \(P h_i=0\), and (19) bounds every absolute projection row sum by \(C\log(2R)\), giving the last estimate.

### 8. The heat part is small and involves only a single pair

We need
\[
        \|\nabla_{x_e}\log B(w)(x,y)\|_q
                     \le C_q L^5/\sqrt t,\qquad 0\le w\le h_0     \tag{23}
\]
when \(x\) is the endpoint in our field law. The same bound holds in the other argument. The gain here is useful when \(R\) exceeds \(t^{1/4}\). We give a local proof with a fixed sufficiently small \(h_0\).

At fixed \(x,y\) the auxiliary site spins of \(B\) have nearest-neighbor factors \(k_\tau(g_v,x_e g_w y_e^{-1})\), where \(\tau=-(\log w)/12\) for \(w>0\). The diagonal case \(w=0\) gives a constant kernel. Choose \(h_0\) so small that all single factors lie in \([1-\delta,1+\delta]\) with
\[
                      6\left[\left(\frac{1+\delta}{1-\delta}\right)^2
                                                -1\right]<1/2 .
\]
Changing one neighbor in a one-site conditional changes its total variation by at most the bracket, since this bounds the likelihood ratio minus one from above after normalization. The log derivative of \(B\) in a fixed left direction at one link is the expectation of the corresponding single factor log derivative. That observable is uniformly bounded and depends on the two incident spins. The derivative of this expectation in any other single-link direction is uniformly bounded as well, by the covariance of two bounded log derivatives and the possible direct derivative at the same factor.

If two background fields agree throughout the incident edges of the ball of radius \(b\) about the link endpoints, the difference of these local expectations is at most \(C 2^{-b}\). To verify this, couple the two finite-volume spin measures by updating one common uniformly chosen site at each step with the largest possible probability of equality under its two conditionals. Such a coupling takes their common density first and then the two residuals. Start with both correct marginals, which remain stationary. Take a subsequential limit of the time-averaged disagreement probabilities at the finitely many sites. At a site with matching incident backgrounds this vector satisfies \(d_v\le c_*\sum_{w\sim v}d_w\), with \(c_*\) the bracket above. Indeed the probability at that site changes only on its own update and the changes telescope in the time average. The conditional disagreement bound follows by changing the differing neighbors successively. Elsewhere \(d_v\le1\). Iterate through the ball and use \(6c_*<1/2\) at each step. The difference of the expectations is bounded by twice the observable bound times the sum of its two disagreement probabilities.

The argument \(x\) can be rotated independently by site gauges without changing the norm of its gradient. Put it in an ordered tree gauge on a spatial cube containing the ball, of side \(O(b+1)\). For \(b=\lceil C_0\log t\rceil\) with \(C_0\) sufficiently large this embeds in the spatial torus. Each link in the ball now differs from identity by \(O_{L^q}(b\sqrt L/\sqrt t)\) using at most \(C b\) plaquette swaps and (8). Set those links, including every edge incident to the ball, to identity. The change in the local log derivative is bounded by the sum of their angular distances times a uniform constant by the preceding derivative calculation. There are \(O(b^3)\) such links and angular distance is at most \(\pi/2\) times chord distance. Compare next with globally flat \(x\), keeping the entire \(y\) fixed. This costs \(O(2^{-b})\) by the coupling argument. At globally flat \(x\) the derivative vanishes because simultaneous conjugation preserves that field and rotates the imaginary tangent at a single varied link through all color directions, while \(B\) is invariant. These bounds prove (23). The comparison is performed at the given background pair before taking norms, so it does not change the field law or require independence of its two endpoints.

Consequently each heat term in (21) satisfies
\[
                        \|B_{iJ}\|_q\le C_q R L^5/t
                                               \le C_q'/R^2        \tag{24}
\]
by the absolute sum of \(z_i\), the scaling of the variation, and (5). The variables used by this term are the patch and the two endpoint fields of this one heat factor. No later derivative across that pair will be needed.

### 9. A finite inverse expansion in the integration by parts

Fix an integer \(J_0\ge2\) large enough that \(t^{-\sigma(J_0-1)}\le t^{-4}\) and put
\[
  N_0=\sum_{k=0}^{J_0-1}(-A)^k,\qquad
  \mathcal D_i=\sum_j (N_0)_{ij}\mathcal L_j,\qquad
  V_i=(N_0 U)_i+\sum_j\mathcal L_j (N_0)_{ij}
                                              +[(-A)^{J_0}X]_i .
\]
Here \(\mathcal D_i\) is a derivation, distinct from the determinant constant \({\cal D}\). The scalar \(V_i\) is also distinct from the spatial site count \(V\). Multiplying (21) by \(N_0\) and using \(N_0(I+A)=I-(-A)^{J_0}\) gives for every smooth test \(Z\)
\[
        \mathbb E_p X_i Z
              =\mathbb E_p\left[\mathcal D_i Z+V_i Z
                              -\sum_J (N_0 B_J)_i Z\right].        \tag{25}
\]
The second term of \(V_i\) is essential, since \(N_0\) is random. No infinite series or pointwise inverse of a random matrix is used.

For indices \(i,l\) in the inner central region the estimates are
\[
 \begin{split}
    \|V_i\|_q &\le C_q R^{-1/2}\sqrt L,\qquad
    \|\mathcal D_l V_i\|_q\le C_q/R,\\
    \|\mathcal D_i X_l-b_{il}\|_q&\le C_q/R,\qquad
    \|(N_0 B_J)_i\|_q\le C_q/R^2 .                                 \tag{26}
 \end{split}
\]
Both the second and third estimates apply to every pair of central positions, without a restriction on their separation. The local objects \(N_0,\mathcal D_i,V_i\) use only the one patch. We give the estimates in detail.

For \(1\le k\le J_0\) use (22), matrix multiplication and Hölder at the finitely many larger fixed orders to get
\[
 \begin{split}
 \|(A^k)_{ij}\|_q
    &\le C_{k,q}\eta^k(K_{\rm loc}^k)_{ij},\\
 \|\mathcal L_l(A^k)_{ij}\|_q
    &\le C_{k,q}t^{-1/2}\eta^{k-1}(K_{\rm loc}^k)_{ij},\\
 \|\mathcal L_h\mathcal L_l(A^k)_{ij}\|_q
    &\le C_{k,q} t^{-1}
              (\eta^{k-1}+{\bf1}_{k\ge2}\eta^{k-2})(K_{\rm loc}^k)_{ij}.
 \end{split}                                                       \tag{27}
\]
The last bound distinguishes two derivatives on the same factor from derivatives on two factors. In particular \(\sum_j\|(N_0)_{ij}\|_q\le C_q\) by the row sums \(O(R)\) of \(K_{\rm loc}\) and (5). Applied to (24) this proves the last line's heat bound in (26). It also converts uniform \(\mathcal L_l\) derivative bounds to \(\mathcal D_l\) derivative bounds by Hölder.

For \(k\ge1\), \((K_{\rm loc}^k)_{ij}\le C_k R^{k-1}\) by bounding the first factor by one and summing columns. Thus the correction to \(\sum_j(N_0)_{ij} b_{jl}\) from \(k\ge1\) costs at most \(C_q\eta\log(2R)\) in \(L^q\), using the column sum of \(b\). The direct error in (22) costs \(C_q\eta\). Both are \(O_q(R^{-1})\) by (5). This proves the third estimate in (26).

For the first term of \(V_i\), the identity contribution uses (20). For \(k\ge1\) we claim
\[
                  \|(A^k U)_i\|_q
                       \le C_{k,q}\theta^k R^{-1/2}\sqrt L .        \tag{28}
\]
For \(j\) in the outer central region use (20), the first estimate of (27) and the row sum. For the other \(j\), \({\rm dist}(i,j)\ge cR\). In each product of \(k\) kernel entries connecting them, one jump has size at least \(cR/k\). Bound that factor by \(C_k R^{-3}\) and sum the rest by their row and column bounds. Thus \((K_{\rm loc}^k)_{ij}\le C_k R^{k-4}\) for these \(j\). In the random sum apply pointwise Cauchy to the row of \(A^k\) and the field \(U\), then Hölder to their two norms. There are \(O(R^4)\) indices and the weights are at least \(1/2\). By (27) the row norm on this set has \(L^{2q}\) bound \(C_{k,q}\eta^k R^{k-2}\), while (18) gives \(C_q R^{3/2}\sqrt L\) for the field norm. This proves (28), including the possible correlations between row and field.

The derivative of the same expression on its matrix factor obeys the identical proof with \(\eta^k\) replaced by \(t^{-1/2}\eta^{k-1}\). Summing these terms costs \(C_q(R/\sqrt t)R^{-1/2}\sqrt L\). Differentiating \(U\) instead costs \(C_q\eta\log(2R)\) by (22) and the row sums, including the identity term. Both are \(O_q(1/R)\) by (5).

The divergence term in \(V_i\) has \(L^q\) norm at most \(C_q R/\sqrt t\) by (27) summed on its row, also when the derivative index runs with the column. A further derivative has norm at most \(C_q(R/t+R^2/t)\) by the last line of (27). The former is \(O(R^{-1/2})\) and the latter \(O(R^{-1})\). Finally the last term of \(V_i\) is bounded by \(C_q\theta^{J_0}\sqrt L\) by (8), (27) and row sums. Its derivative is bounded by
\[
             C_q\left[(R/\sqrt t)\theta^{J_0-1}\sqrt L
                                  +\theta^{J_0}\right]
\]
since \(\|\mathcal L_l X_j\|_q\le C_q\) by (19), (22). This is smaller than \(C_q/R\) for the fixed choice of \(J_0\). All these derivative estimates were uniform in the index of \(\mathcal L_l\). Converting to \(\mathcal D_l\) proves (26).

### 10. Closing the induction by straight-strip sums

Let \(Y=\sum_{i\in I}c_i X_i\) with at most \(R\) distinct inner central scalar coordinates and deterministic \(|c_i|\le1\). From (19) and (26),
\[
    \Big\|\sum_{i\in I}c_i\mathcal D_i Y\Big\|_q\le C_q R,\qquad
    \Big\|\sum_{i\in I}c_i\left(V_i-\sum_J(N_0 B_J)_i\right)\Big\|_q
                                                   \le C_q\sqrt{R L}.
\]
Indeed the leading contraction is \(c^* b c\le2\sum_i|c_i|^2\), and the errors from at most \(R^2\) entries cost \(O_q(R)\). For an even integer \(q\ge2\) use \(Z=Y^{q-1}\) in (25) and sum with these coefficients. With \(M=\|Y\|_q\),
\[
             M^q\le C_q R M^{q-2}+C_q\sqrt{R L}\,M^{q-1},
                  \qquad \|Y\|_q\le C'_q\sqrt{R L}.                 \tag{29}
\]
Larger even integers cover all the needed fixed orders.

Any width-one rectangle of length \(l\le R/20\) fits inside the inner central region of an admissible patch, by spatial translation and the following depth choice. If the center depth lies within \(R/2\) of a physical end, use that physical bottom. Otherwise place an interior interval of length \(R\) around it, shifting by at most a bounded number of sites to avoid a physical end. The margin \(R/4\) on the artificial sides is then available. This works at either end since \(r\ge4R\).

Use the common ordered frames on such a patch. Order the \(l\) faces along the long direction, starting them along the same straight side. Take the inverse oriented face word if needed. Write \(T_j\) for parallel transport along this side from its starting point to the base of the \(j\)-th face in the hatted links, and \(Q_j=T_j\widehat U_{f_j}^{\pm1}T_j^{-1}\), where \(\widehat U_{f_j}\) is the hatted face holonomy. The product of the \(Q_j\) in reverse face order is the rectangle holonomy up to conjugation and choice of orientation. This follows by canceling the shared edges successively. The scaled imaginary entries of \(Q_j\) are rotations of the corresponding \(X_{f_j}\), with a common orientation sign. Write \(O_j={\rm Ad}\,T_j\). The differences obey
\(\|O_{j+1}-O_j\|_q\le C_q\eta\)
by (11), since the transports differ by one hatted link. In these formulas matrix norms are ordinary Euclidean operator norms.

For \(S_j=\sum_{i=1}^j X_{f_i}\) use (29) componentwise. Summation by parts gives
\[
 \begin{split}
    \sum_{j=1}^l O_j X_{f_j}
       &= O_l S_l+\sum_{j=1}^{l-1}(O_j-O_{j+1})S_j,\\
    \Big\|\sum_{j=1}^l O_j X_{f_j}\Big\|_q
       &\le C_q(1+R\eta)\sqrt{R L}.
 \end{split}
\]
This step handles the fact that the transports along the straight side need not agree with the paths used to define the hatted fields. In particular the rotations are random and are not admissible as deterministic coefficients in (29).

The difference between \(\sqrt t(\prod Q_j-1)\) and the sum of the scaled imaginary deviations is bounded by \(C\sqrt t(\sum_j|Q_j-1|)^2\). Expand the product by telescoping and bound each preceding product's distance to one by the preceding sum of distances. For the real deviations use \(1-\operatorname{Re}Q_j=|Q_j-1|^2/2\). By (8) the error has \(L^q\) norm at most \(C_q R^2 L/\sqrt t\), which is \(O_q(\sqrt{R L})\) by (5). This proves (4) at the new exponent.

The induction starts with (8). In particular (11), the good event, the replicated tail and the finite variation estimates at a given scale used only the straight strips at the **preceding** scale. Estimate (29) was derived after those bounds and closes the next step. All invocations of higher moments require only finitely many fixed orders for any chosen final order, since the exponent list and inverse expansion lengths are fixed before \(t\) grows.

### 11. Two local replacements at the final scale

Take patches at each of the four arm ends of \(W_p\) with the final \(R\), each using the physical end as its bottom. Their links are disjoint. For any two inner central indices \(i,j\) of a single patch and any test \(Z\) on disjoint patches, apply (25) first to \(X_j Z\) and then at \(j\) to \(V_i Z\). There is no derivative on \(Z\). This gives
\[
 \mathbb E_p[(X_iX_j-b_{ij})Z]
   =\mathbb E_p\left[
    \left(R_{ij}-\sum_J
      ((N_0 B_J)_i X_j+(N_0 B_J)_j V_i)\right) Z\right],
\quad
 R_{ij}=\mathcal D_i X_j-b_{ij}+\mathcal D_j V_i+V_j V_i .          \tag{30}
\]
This identity holds against all smooth such tests and by integration on the unchanged variables against bounded measurable ones. The local residual \(R_{ij}\) depends only on the selected patch and has every fixed \(L^q\) norm at most \(C_q L/R\) by (26). Each heat residual in (30) has norm at most \(C_q\sqrt L/R^2\) by (8), (26). Its dependence on the second endpoint is permitted, and it is charged directly before any further integration by parts.

In the product of two centered quadratics on two distinct patches first apply (30) at the first patch. The heat terms cost \(C L^{3/2}/R^2\) by Hölder since the second centered quadratic has second norm \(O(L)\). For the ordinary residual, apply (30) at the second patch with the first local residual as test. This is permitted by disjointness. The products of residuals cost at most \(C L^2/R^2\). In particular
\[
             |\mathbb E_p[(X_i X_j-b_{ij})(X_k X_l-b_{kl})]|
                                        \le C L^2/R^2               \tag{31}
\]
for the two patch pairs of indices. Applying either local error in absolute value before the second replacement would not give (31).

Use congruent patches within each of the signed pairs in (1) so the matching Gaussian diagonal terms cancel. Sum (31) over the three colors and expand the two differences. The scaled price identity \(2t p_f=|X_f|^2+t p_f^2\) and (8) cost at most \(C L^3/t\) in the scaled product by Cauchy. This is at most \(C L^2/R^2\) under (5). Since \(R\asymp t^a\), this proves the first line of (1).

Finally the exact interpolation in YM-R292 (13) and the one-sided expansion in its (25) give
\[
 K(s)=\int_0^h\mathbb E_p\,\partial_p\log W_p\,dp,\qquad
 \partial_p\log W_p
   =4\sum_f(p_f(x_1)-p_f(x_2))(p_f(y_1)-p_f(y_2))+O(V h^{1/4}).
\]
There are \(3V\) spatial plaquettes. This proves the second line of (1), with nonnegativity also following from \({\rm Tr}\,A_s^4\le({\rm Tr}\,A_s^2)^2\). In the physical range of the Result choose \(2a>2/3-\delta\). The first contribution vanishes even with the logarithmic factor, and \(V h^{5/4}\le (t^{2+2/3-\delta})^{5/4}V^{-1/4}\to0\).

## Not done / not checked

GAP: the induction has strict power slack at every stage and requires \(r\ge8t^a\). It does not give an estimate at the endpoint \(a=1/3\). The rate applies to the double plaquette coefficient, while the heat remainder still uses the small-intensity expansion. Even the improved window has diverging heat time on a logarithmic physical trajectory. There is no unsmoothed Wilson seed, continuum construction or mass-gap proof here.

## Resume here

Check the spatial event repetition (9)–(10), the overlap count (17), the derivative of the inverse coefficients in (25)–(28) and the change of color frame in (29). For an improvement beyond this exponent, the two limiting requirements in (5) concern different losses, the ordered link error inside the nonlinear chart and the squared deviation in the linear curl approximation.
