# YM-R310 | Dilation of the projected curvature and a signed fourth moment

## Result

Take the fundamental \(SU(2)\) Wilson geometry and the interpolated law of YM-R292. Use spatial sides \(n=4r=2m\), \(V=n^3\), ordinary step \(T_t\), the free round spatial link Hamiltonian \(H=-\sum_e\Delta_e\), and
\[
 A_s=e^{-sH/2}T_t^r e^{-sH/2},\quad
 K(s)=2\log{\rm Tr}\,A_s^2-\log{\rm Tr}\,A_s^4,\quad h=e^{-12s}.
\]
Put \(\ell=\lfloor t^{1/6}\rfloor,\ r\ge\ell\log(2+t)\), with \(t\) sufficiently large. At the varying join \(W_p\), \(0\le p\le h\le h_0\) for a sufficiently small fixed \(h_0\), write \(x_1,x_2\) for the two incoming and \(y_1,y_2\) for the two outgoing spatial fields. Let \(p_f(x)=1-\operatorname{Re}U_f(x)\) denote the price of a magnetic face, using its unit quaternion holonomy. The parameter \(p\) without a face index is the join parameter. Take \(\ell\ge4,\ \ell^3\le\sqrt t,\ 2\ell<r\). Bounds uniform in \(p\) include both endpoints. We obtain
\[
 \boxed{\quad
 \left|\mathbb E_p
    [(p_f(x_1)-p_f(x_2))(p_f(y_1)-p_f(y_2))]\right|
                         \le \frac{C}{t^2\ell^2} .
 \quad}                                                            \tag{1}
\]
In fact the two pairs may use different faces. Section 5 treats arbitrary bilinear coordinates in central regions, and higher products on disjoint groups of patches.

Consequently the degree-four seam term in YM-R292 gives
\[
 \boxed{\qquad
       0\le K(s)\le C\frac{Vh}{t^2}
                         \left(\ell^{-2}+t^2 h^{1/4}\right).
 \qquad}                                                          \tag{2}
\]
At \(t\asymp\log M,\ m=LM\) with fixed positive multiplier and integral periods, \(K(s)\to0\) uniformly on \(Vh/t^2\le a(t)\) for every nonnegative \(a(t)=o(t^{1/3})\).

The improvement uses a finite change of variables on a patch. Its Jacobian cancels the entire Gaussian volume term in an exponential moment, leaving an error proportional to the size of the boundary. In the signed test we keep the first integration-by-parts error as a local random variable until the second subtraction.

## Labels

**conjectured**. Paper argument using the pairing formula YM-R292 (13), the pressure and moment estimates YM-R292 (14), the spatial comparison YM-R292 (16), the finite projection and potential estimates YM-R292 (17), and the heat expansion YM-R292 (25). At the small intensities considered the individual heat link factors lie in \([1/2,2]\) with bounded one-link log derivatives. Bounds on each site-integrated log derivative follow by averaging. We rederive the variation in this frame and the interior estimate below. Equation numbers without a note identifier refer to the present note. No new model, measurement or formal replay.

## Evidence

### 1. The law, the patch and the inputs

For \(w>0\) let \(B(w)\) be the free spatial link heat kernel at heat time \(-(\log w)/12\), averaged over site rotations of one endpoint. Set \(B(0)=1\). With \(R=T_t^r\) and the paired fields on either side of the join, use
\[
 \begin{split}
 W_p(x,y)&=B(p)(x_1,y_1)B(p)(x_2,y_2)
                  B(h-p)(x_1,y_2)B(h-p)(x_2,y_1),\\
 {\cal Z}(p)&={\rm Tr}[(R\otimes R)W_p(R\otimes R)W_h].
 \end{split}
\]
Expectation \(\mathbb E_p\) uses the normalized integral with the original ordinary link variables in all four arms and these integrated join factors. A derivative of the log of one \(B\) at one endpoint link is bounded by an absolute constant. Indeed after site integration it is an average of the single factor log derivative in a positive probability. At these heat times the individual kernel is between \(1/2\) and 2 with bounded first derivatives, by the heat estimates of YM-R281 and YM-R292. The derivative depends only on the two incident endpoint fields, though it may involve their entire spatial extents.

Read inward from the selected end of an arm. Use a patch of spatial sites \(\{0,\ldots,\ell-1\}^3\) and depths \(0,\ldots,\ell\). A central region will mean spatial distance at least \(\ell/5\) from the lateral boundary and depth at most \(\ell/2\), requiring the whole specified face inside this region. Translates of the patch are allowed. Use only one patch per chosen arm end. Patches at opposite ends of a single arm have disjoint links since \(2\ell<r\) eventually. All edges and faces of each patch include only cells wholly contained in it. Give magnetic faces on either temporal end weight \(1/2\), all other faces weight one. These weights are \(w_i\) on each scalar face and color index \(i\). Use the corresponding inner product and norm \(\langle\, ,\,\rangle_w,\ |\cdot|_w\). Write
\[
                 S_B=\sum_{f\text{ in patch}}w_f p_f .
\]
The measure on all links before normalization has density \(\Omega\) relative to product probability Haar.

We use the following inputs uniformly in \(p,h\). First, for every patch face, \(\mathbb E_p e^{t p_f/8}\le C\) by YM-R292 (14). Second, for \(0<\gamma\le1/2\),
\[
       \log\mathbb E_p e^{\gamma t S_B}
                 \le \tfrac12 d_*\log\frac1{1-\gamma}+C\ell^3,
          \qquad d_*=9\ell(\ell-1)(\ell-2)^2 .                     \tag{3}
\]
To see the boundary count, for each of the first \(\ell\) ordinary steps assign to each spatial unit cube one quarter of every magnetic price on its six faces at each end of the step and one quarter of every electric price based on its twelve edges. Each magnetic face belongs to two cubes and each spatial edge to four. Thus the full allocation gives the two magnetic half weights and all electric prices for each step. Take all cubes meeting any spatial patch cell, at most \((\ell+1)^3\) cubes, including those incident on the outside of a lateral side. The resulting nonnegative allocation dominates \(S_B\). By the spatial comparison of YM-R292 (16), its log moment is at most the fraction \((\ell+1)^3/V\) of the full first-\(\ell\)-step log moment. Equation (14) there bounds the latter by \(V\ell[(9/2)\log(1/(1-\gamma))+C/\ell]\). Use \(9\ell(\ell+1)^3-d_*=O(\ell^3)\) and \(\gamma\le1/2\). No independence of patch boundaries is assumed.

Let \(d_B\) be the link curl on the patch. The allowed subspace consists of variations vanishing on every link tangent to a lateral side or the top at depth \(\ell\). Bottom tangential links are allowed away from the lateral sides. Denote by \(d\) the restriction to allowed links, by \(\Pi\) the weighted orthogonal projection onto its range and by \(P=I-\Pi\) the complementary projection. Every face incident to an allowed link is included with its actual ordinary action weight. Use the direct sum of projections if several patches are chosen. Write
\[
       h_i=\Pi(\delta_i/w_i),\qquad b_{ij}=\langle h_i,h_j\rangle_w .
\]
By YM-R292 (17) there are allowed potentials \(z_i\) with \(d z_i=h_i\) and
\[
   \|z_i\|_1\le C\ell,\quad \|z_i\|_\infty\le C,\quad
   \|h_i\|_1+\|P(\delta_i/w_i)\|_1\le C\log(2\ell).                 \tag{4}
\]
These are ordinary coordinate norms on deterministic arrays. The potentials used in (4) need not be in temporal gauge.

For the dilation a **different** right inverse is convenient. On allowed spatial links only, setting the temporal components to zero, \(d\) is a bijection onto \({\rm ran}\,d\). A gradient can remove the temporal components of any allowed variation by summing them from the top, using a potential zero at the top and on the lateral sides. A spatial variation with zero temporal components is determined by its electric curls and its zero top value. This proves bijectivity and gives rank \(d_*\) on each patch by counting colors, directions, positions and depths. Denote its inverse by \(D\). Every component of \(D c\) is a signed sum of at most \(\ell\) components of \(c\), for \(c\in{\rm ran}\,d\).

### 2. Frames and local integration by parts

For each patch first transport along ordered monotone paths in the **top** spatial plane from its lower spatial corner, then straight down the temporal column to the required site. Orient temporal links downward for these coordinates, using inverses where necessary. All cochain signs refer to these orientations. In particular a link's path to its tail omits that link. Write the path product as \(g_v\), and let
\[
 \widehat U_e=g_v U_e g_w^{-1}\quad(e=(v,w)),\qquad
 \widehat U_f=g_v U_f g_v^{-1},\qquad
 a_e=\sqrt t\,{\rm Im}\widehat U_e,\qquad X_f=\sqrt t\,{\rm Im}\widehat U_f .
\]
The temporal links have \(\widehat U_e=1\). The frame of every site is fixed when the allowed spatial links alone are changed. Keeping the top, temporal and other exterior links fixed, the allowed hatted spatial variables still have product Haar as reference, by independent left and right translations.

In what follows \(\|Y\|_q=(\mathbb E_p |Y|^q)^{1/q}\) for random scalars and finite vectors, and we write \(\||Y|_w\|_q\) for a random array norm. All constants may depend on a fixed finite moment order \(q\ge2\). All such estimates are under the original interpolated law. They need no new moment assumption in a changed law.

For every patch link and face one has
\[
 \begin{split}
  \|\widehat U_e-1\|_q&\le C_q\ell/\sqrt t,\qquad
  \|\widehat U_f-1\|_q\le C_q/\sqrt t,\\
  C_B&=d_B a,\qquad X=C_B+\xi,\qquad
  \sup_i\|\xi_i\|_q\le C_q\ell^2/\sqrt t\le C_q/\ell .              \tag{5}
 \end{split}
\]
For the first bound, append the link to the path to its tail and commute it past the later directions of the ordered path, including the downward segment. Each of \(O(\ell)\) swaps costs at most one face distance. Use the face moment in Section 1. For the second line expand the product of the four factors or inverses about identity, keeping the oriented linear imaginary parts. Terms with at least two deviations cost the displayed bound by Hölder. The real part of a unit link minus one is minus half its squared distance to one. Thus even replacing linear real deviations by zero has this error bound.

Set \(G=\Pi X,\ U=P X\). Here \(U\) without a link or face index on a holonomy denotes the residual array. We spell out a local version of YM-R292 (19) because its error structure matters. Let \(\mathcal L_i\) be the variation \(t^{-1/2}\partial_i\), where \(\partial_i\) sums left multiplications by the transported imaginary directions \(g_v^{-1} b g_v\) on the allowed links, with the deterministic coefficients of \(z_i\) in (4) in the three color directions \(b\). Each summand has zero Haar divergence since its frame omits that link. These variations include allowed temporal links and can change descendant frames. The dilation in Section 3 changes only allowed spatial links, so all its frames are fixed. Then
\[
 \begin{split}
  -\mathcal L_i\log\Omega &=G_i+E_i+\sum_J E_{iJ},\\
  \mathcal L_i G_j&=b_{ij}+E'_{ij},\qquad
  \mathcal L_i U_j=E''_{ij},\\
  \|E_i\|_q+\|E'_{ij}\|_q+\|E''_{ij}\|_q&\le C_q/\ell,\qquad
                           \|E_{iJ}\|_q\le C_q/\ell^2 .              \tag{6}
 \end{split}
\]
The first three error types are functions of the patch of \(i\) alone when \(i,j\) are there. For \(j\) in another patch the derivatives and \(b_{ij}\) are zero. Each \(J\) is an incident heat factor, so \(E_{iJ}\) depends only on the two paired endpoint fields and the patch variables used in the variation. There are at most two such factors at one endpoint.

Indeed the ordinary action derivative contains the pairing of \(X\) with \(d z_i\) in the stated weights. The error per direction and incidence before multiplying by \(z_i\) is \(O_{L^q}(\ell/\sqrt t)\). The inserted color is transported through at most four hatted links, and in the price derivative it pairs with the scaled face deviation, which has bounded higher moments by Section 1. Derivatives of the face's conjugating path drop out of its price. Summing with (4) gives the ordinary error. In the heat factors the sum costs at most \(C\|z_i\|_1/\sqrt t\le C/\ell^2\). For the derivative of \(X\) itself the direct error is \(O_{L^q}(\ell/\sqrt t)\) per output coordinate by the supremum bound in (4). A differentiated path contributes a commutator with the face, costing \(O_{L^q}(1/\sqrt t)\) per unit input after rescaling, with path sum bounded using \(\|z_i\|_1\). Thus \(\mathcal L_i X=h_i+O_{L^q}(\ell/\sqrt t)\) coordinatewise. Pair with the two projection columns in (4). The cost \(\ell\log(2\ell)/\sqrt t\) is at most \(C/\ell\). This proves (6), including its locality.

For every fixed \(q\ge2\),
\[
                       \sup_i(\|G_i\|_q+\|U_i\|_q)\le C_q .           \tag{7}
\]
For an even integer \(q\), integrate by parts against \(G_i^{q-1}\), using (6) and \(0\le b_{ii}\le2\). For \(M=\|G_i\|_q\) one gets
\(M^q\le(q-1)(2+C_q/\ell)M^{q-2}+(C_q/\ell)M^{q-1}\).
This bounds \(M\), and \(U=X-G\) gives the rest. Larger even integers cover every fixed finite order.

### 3. Exact dilation in the linear curl coordinates

On a single patch put \(G_0=\Pi C_B,\ V_0=P C_B\), and \(z=D G_0\) on the allowed spatial links, zero elsewhere. By (4), (5), (7),
\[
            \sup_i\|(G_0)_i\|_q\le C_q,\qquad
            \sup_e\|z_e\|_q\le C_q\ell .                           \tag{8}
\]
Indeed \(\|\Pi\xi\|_q\) coordinatewise is at most \(C_q\log(2\ell)/\ell\). The inverse \(D\) then uses only the electric sums of Section 1. There is no factor \(\log\ell\) on the right of (8).

Fix \(\gamma=1/2,\ \beta=(1-\gamma)^{-1/2}\). Change the allowed spatial coordinates by
\[
                     a'=a+(\beta-1)z .
\]
These are defined algebraically throughout the original probability space, before testing any chart condition. With the exterior fixed, \(C_B=d a_{\rm int}+c_{\rm ext}\), where \(a_{\rm int}\) denotes just the allowed spatial array and \(c_{\rm ext}\) is fixed. Hence \(z=a_{\rm int}+D\Pi c_{\rm ext}\) on the allowed spatial coordinates. It follows that
\[
 \begin{split}
  \frac{\partial a'_{\rm int}}{\partial a_{\rm int}}&=\beta I_{d_*},\\
  C'_B=d_B a'&=\beta G_0+V_0,\qquad
  |C_B|_w^2-(1-\gamma)|C'_B|_w^2=\gamma|V_0|_w^2 .                 \tag{9}
 \end{split}
\]
This is an affine transformation conditional on the exterior. There is no differentiation through the top gauge or through any altered temporal link.

Let \(\mathcal A\) be the event that every original allowed hatted spatial link has distance at most \(1/2\) from identity and every corresponding \(|a'_e|\le\sqrt t/2\). Its complement has probability at most \(C_N\ell^{-N}\) for every fixed \(N\). Indeed (5) and (8) give each failure probability at most \(C_q(\ell/\sqrt t)^q\) and there are \(O(\ell^4)\) links. On \(\mathcal A\) use the positive real hemisphere for both the old and the new links, restoring the latter by
\[
                   \widehat U'_e=(\sqrt{1-|a'_e|^2/t},\,a'_e/\sqrt t).
\]
This branch was already the true one for the original changed links. Undo the unchanged frames after the change. The map is one-to-one on the chart event at fixed exterior. The Haar element there is
\((2\pi^2)^{-1}t^{-3/2}(1-|a_e|^2/t)^{-1/2}\,d^3a_e\).
The log of the reference Jacobian is bounded below by
\[
             d_*\log\beta-C\sum_{e\text{ changed}} |a_e|^2/t.       \tag{10}
\]
This follows from (9) and the log of the ratio of the new Haar density to the old. Its negative correction has \(L^q\) norm at most \(C_q\ell^6/t\) by (5).

For coordinates before and after the change,
\[
 \left\|{\bf1}_{\mathcal A}
        \left(t S_B-\tfrac12|C_B|_w^2\right)\right\|_q
   +\left\|{\bf1}_{\mathcal A}
        \left(t S'_B-\tfrac12|C'_B|_w^2\right)\right\|_q
                         \le C_q\ell^3 .                            \tag{11}
\]
For the new links on \(\mathcal A\), \(|\widehat U'_e-1|\le C|a'_e|/\sqrt t\), so the estimates of (5) on the link deviations apply with the indicator, by (8). Unchanged links use (5) directly. The four-component vector \(\sqrt t(\widehat U'_f-1)\) differs from \((0,(C'_B)_f)\) in each indicated \(L^q\) norm by at most \(C_q\ell^2/\sqrt t\). This uses the real-part identity and the same four-link expansion as in (5). The leading vector has bounded moments by (5), (8), (9). Compare the squares by Hölder, then sum over \(O(\ell^4)\) faces. The same proof covers the original links. This estimates the change at the actual original samples and avoids a maximum-based logarithmic loss in (11).

Only ordinary prices in \(S_B\) can change. Every incident face has its complete action weight there. For instance a magnetic face on the bottom has exactly the one half weight in that arm. A link which could touch a face outside the spatial patch in a transverse direction would be tangent to a lateral side and is fixed. The heat factors cost at most \(C\ell^3\) in absolute log change, because only that many bottom links can change and the one-link log derivatives are bounded on the compact spheres. One can integrate each derivative along a shortest great-circle arc.

Apply the change of variables to the integral of \(e^{\gamma t S_B}\Omega\), restricting the target to the image of \(\mathcal A\). All integrands are nonnegative. Combining (9)–(11) and the heat bound, there is a nonnegative random error \(R_0\), zero off \(\mathcal A\), with \(\|R_0\|_q\le C_q\ell^3\), such that
\[
 \mathbb E_p e^{\gamma t S_B}
     \ge \beta^{d_*}\mathbb E_p
          \big[{\bf1}_{\mathcal A}
                  e^{\gamma|V_0|_w^2/2-R_0}\big] .                 \tag{12}
\]
Indeed the ordinary log weight ratio including the target exponential is \(t S_B-(1-\gamma)t S'_B\). In particular the gain in (12) multiplies the **complementary** linear projection. Taking logs in (3) cancels the full \(d_*\log\beta\) from (12).

For \(v\ge0\) this gives
\[
 \Pr_p\{\mathcal A,\ \gamma|V_0|_w^2/2-R_0>C\ell^3+v\}\le e^{-v}.
\]
Take a positive part and integrate the tail. By the moment bound on \(R_0\),
\[
                    \big\||V_0|_w^2\big\|_q\le C_q\ell^3          \tag{13}
\]
for every fixed finite order. To remove the indicator use the deterministic bound \(|V_0|_w^2\le C\ell^4 t\) from the link chart coordinates and the arbitrary-power bound on \(\mathcal A^c\). All estimates of restricted expressions mean that undefined expressions off the chart are extended by zero.

### 4. Interior estimate for the complementary projection

The field \(V_0=P d_B a\) is the difference of two exact curls on the patch, so \(d_2V_0=0\) for the next incidence \(d_2\). Its pairing with every allowed curl is zero. Reflect in the bottom plane with the ordinary cochain signs, even on magnetic faces and odd on electric faces. Every reflected cube lies on one side, so the extended field remains closed. Pairing it with the curl of an interior link test is twice the weighted pairing with the symmetrized test restricted to the patch. The bottom fixed magnetic plane has precisely the half weight for this assertion. The ordinary curl adjoint therefore vanishes away from the sides and the two copies of the top. Since \(d_2^*d_2+d_1d_1^*\) on faces is the componentwise positive lattice Laplacian, each reflected component is harmonic there.

It follows at any central coordinate \(i\) that
\[
                       |(V_0)_i|\le C\ell^{-2}|V_0|_w .             \tag{14}
\]
For clarity, the interior estimate in YM-R286 (18) or YM-R292 Section 8 uses a box of radius \(c\ell\) centered on the face coordinate, staying in the harmonic region. For a scalar component \(v\) and a cutoff \(\chi\) supported in the box, test the harmonic equation by \(\chi^2v\). On neighboring pairs the identity
\[
   (v_x-v_y)(\chi_x^2v_x-\chi_y^2v_y)
       =(\chi_xv_x-\chi_yv_y)^2-v_xv_y(\chi_x-\chi_y)^2
\]
bounds first differences on a smaller box by \(C\ell^{-1}\|v\|_2\) in second norm for a cutoff of slope \(C/\ell\). Iterate through order three on nested boxes, since differences remain harmonic in the smaller regions. For a final cutoff equal to one near the center, obtained by sampling a smooth cutoff at scale \(\ell\), the product rule and Parseval give
\(\int (1+\ell^2\omega)^3|\widehat{\chi v}|^2\le C\|v\|_2^2\),
where \(\omega=\sum_{j=1}^4|e^{ik_j}-1|^2\). The reciprocal weight integrates to \(O(\ell^{-4})\) by rescaling near zero. Fourier inversion and Cauchy give (14), using the bounded reflection multiplicity.

Now \(U=V_0+P\xi\). From (4), (5), (13) and (14), for all central scalar coordinates and all fixed \(q\ge2\),
\[
          \|U_i\|_q\le C_q\left(\ell^{-1/2}
                          +\ell^{-1}\log(2\ell)\right)
                        \le C'_q\ell^{-1/2}.                       \tag{15}
\]
In particular \(\mathbb E_p|U_f|^4\le C/\ell^2\) for each central face. This step uses spatial and depth margins only, so the constants are independent of the particular central coordinates, even if their mutual distances grow with \(\ell\).

### 5. Local replacement before taking a signed product

Let \(\mathcal G\) be the expectation of a centered real Gaussian array \(g\) of covariance \(b_{ij}\). This covariance is a Gram matrix, and its cross-patch entries vanish. Throughout this section choose at most one patch per arm end and keep the patches disjoint, including their frame links and top planes. The two ends of an arm are separated since \(2\ell<r\). A heat residual uses the entire two endpoint slices coupled by that factor. Any other test in a replacement must be independent as a function of the links on which that variation acts. Consider a polynomial \(A(X)\) in central scalar coordinates of a group of patches. Its degree is bounded by a fixed integer and its monomial coefficients have sum of absolute values at most one. Indices may repeat. An arbitrary finite coefficient norm is allowed by multiplying the bounds by that norm. We use
\[
       \beta_A=
       \begin{cases}
         1,&\mathcal G(\partial_i A)(g)=0\ \text{for all }i,\\
         1/2,&\text{otherwise}.
       \end{cases}
\]
Here \(\mathcal G(\partial_i A)(g)\) denotes the Gaussian expectation of the polynomial derivative. The first case includes every even polynomial, in particular any quadratic form without a linear term.

There exist a random variable \(R_A\) on this group alone and finitely many \(R_{AJ}\), each involving this group and at most one other endpoint through a single incident heat factor, such that for every bounded test \(Z\) of other disjoint patch groups,
\[
 \begin{split}
 \mathbb E_p[(A(X)-\mathcal G A(g))Z]
     &=\mathbb E_p[(R_A+\sum_J R_{AJ})Z],\\
       \|R_A\|_q&\le C_q\ell^{-\beta_A},\qquad
                \sum_J\|R_{AJ}\|_q\le C_q\ell^{-2}.                 \tag{16}
 \end{split}
\]
The constants also depend on the degree bound. The equality is an identity of tested expectations. We do not assert that the original polynomial is close to its Gaussian mean as a random variable.

To prove (16), expand \(A(G+U)\). In a monomial with a factor \(G_i\), let \(B\) be the remaining product of \(G,U\). Since \(\mathcal L_i Z=0\), (6) gives
\[
      \mathbb E_p[G_i B Z]=
           \mathbb E_p[(\mathcal L_i B-E_i B-\sum_J E_{iJ}B)Z].
\]
The main terms in \(\mathcal L_i B\) contract \(G_i\) with each remaining \(G_j\) by \(b_{ij}\). Stop the recursion on every error term. Each stopped ordinary term is a function of the group alone with \(L^q\) norm \(O_q(\ell^{-1})\). Each stopped heat term uses only that single incident pair beyond the group and has norm \(O_q(\ell^{-2})\). These estimates follow by Hölder at sufficiently high fixed orders in (6)–(7). The derivative of a remaining \(U_j\) gives only an ordinary error. The number of contractions and stopped terms per monomial is bounded in terms of its degree. The argument also permits any test independent of the variables being differentiated, by integration in the corresponding fibers, followed by truncation if required.

Iterate only the main contractions until there are no \(G\) factors left. The resulting polynomial is the Gaussian average of \(A(g+U)\) with \(U\) held fixed as a formal argument. This follows by pairing the Gaussian coordinates, or by the same integration by parts for a finite Gaussian vector. Its constant term is \(\mathcal G A(g)\) and its linear coefficients are the stated derivative expectations. All remaining terms have at least two \(U\) factors and hence norm \(O_q(\ell^{-1})\) by (15), with coefficient sums bounded using \(|b_{ij}|\le2\). The possible linear terms have norm \(O_q(\ell^{-1/2})\). Combining these and the stopped terms gives (16). In particular no derivative of an earlier error is required.

For a fixed number \(k\) of polynomials on mutually disjoint patch groups this proves
\[
   \left|\mathbb E_p\prod_{\alpha=1}^k
             (A_\alpha(X)-\mathcal G A_\alpha(g))\right|
                        \le C\ell^{-\sum_\alpha\beta_{A_\alpha}} .    \tag{17}
\]
In each term apply (16) to one remaining group. With an ordinary residual remove that group and keep its residual as a multiplier. With a heat residual remove its group and, if a second still active group contains the other incident endpoint, leave that second polynomial unreplaced and remove the second group as well. The cost \(\ell^{-2}\) pays for both exponents. No later variation acts on an already retained multiplier, by disjointness and the distinct endpoints. At the end use Hölder with fixed orders for the residuals and any unreplaced factors. The latter have bounded fixed moments by (5) and the face bound. This proves (17) also for groups containing more than one patch. The groups and the patches must be chosen so no later variation changes a previous multiplier. With at most one patch per ordinary endpoint and the separation of Section 1, the rule above ensures this property.

For example take \(A=X_iX_j\) for any two central coordinates in one group, and \(B=X_kX_l\) in another, allowing each pair to range over different patches of its own group. Then
\[
        |\mathbb E_p[(X_iX_j-b_{ij})(X_kX_l-b_{kl})]|
                                                  \le C/\ell^2.     \tag{18}
\]
Both subtractions are necessary for this argument. There is no smallness claim on an arbitrary mixed moment within a single patch.

### 6. The signed seam coefficient

Apply (17) to
\[
       |X_f(x_1)|^2-|X_f(x_2)|^2,\qquad
       |X_{f'}(y_1)|^2-|X_{f'}(y_2)|^2 .
\]
The notation denotes the three-color curvatures in patches at the indicated endpoints. Use congruent patches with identical central indices within each pair. Either pair can be translated to its own chosen face. The Gaussian averages cancel by identical geometry, and each polynomial has zero derivative average. The expectation of the product is \(O(\ell^{-2})\). Using \(2t p_f=|X_f|^2+t p_f^2\) and \(\|t p_f^2\|_2\le C/t\) from the face moment, the price conversion adds \(O(1/t)\) in the scaled product by Cauchy. This proves (1).

Finally YM-R292 (13), (25) gives
\[
  K(s)=\int_0^h\mathbb E_p\,\partial_p\log W_p\,dp,\qquad
  \partial_p\log W_p
     =4\sum_f(p_f(x_1)-p_f(x_2))(p_f(y_1)-p_f(y_2))
                                                 +O(Vh^{1/4}).
\]
The coefficient comes from \(\operatorname{Tr}U_f=2(1-p_f)\). The product involves \(3V\) magnetic faces and the integrated remainder is \(O(Vh^{5/4})\). Nonnegativity follows from \({\rm Tr}\, A_s^4\le({\rm Tr}\, A_s^2)^2\). This proves (2). In the stated physical range the first contribution is \(O(a(t)\ell^{-2})=o(1)\) and the second is at most \(C(t^2a(t))^{5/4}V^{-1/4}=o(1)\).

## Not done / not checked

GAP: the signed estimate pays for two powers of the patch size in the leading seam coefficient. The remainder in (2) still uses the small-intensity expansion of YM-R292. Neither this estimate nor (17) by itself controls an entire fixed-intensity seam or removes the heat. The argument provides no physical seed or mass-gap proof.

## Resume here

Audit the conditional coordinate map (9), the change-of-density sign in (12) and the two distinct supports of stopped errors in (16). A larger-scale comparison would need suitable moment and determinant bounds at that larger scale.
