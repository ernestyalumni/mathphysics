# YM-R290 | Connected responses at two separated changes of pairing

## Result

Take the ordinary fundamental \(SU(2)\) Wilson transfer \(T\), even time period \(m=2r\ge4\), spatial side \(n=2m=4r\), spatial volume \(V=n^3\), and fixed coupling \(t\ge0\). The ordinary cost is
\[
                K_m=2\log{\rm Tr}\,T^m-\log{\rm Tr}\,T^{2m}.
\]
Use two copies and two places where the copies can be joined, separated in both directions by \(r\) ordinary Wilson steps. At the first join use four genuine heat plaquette layers. Their intensities are \(p,p,1-p,1-p\), associating the two possible pairings of the copies. At the opposite join choose either the direct or the switched pairing. Let \(m_{p,0}\) be the signed local mark at one spatial site of the first join in Section 2. We obtain the exact identity
\[
 \boxed{\qquad
       K_m=\frac V2\int_0^1
            \big(\mathbb E_{11\mid p,1}-\mathbb E_{11\mid p,0}\big)
                         m_{p,0}\,dp .
      \qquad}                                                      \tag{1}
\]
The two laws in the difference have identical local weights near the measured site. Only the pairing of the opposite join changes. The mark uses bounded spatial support, for all the volumes, and an integrable envelope \(C(1+t)^2[1+p^{-3/4}+(1-p)^{-3/4}]\). In particular an integrated signed response less than \(1/(10V)\) suffices for \(K_m<1/20\). An equivalent expression integrates a sum of connected correlations of local marks at the separated joins.

There is an analogous exact connected formula for the trace curvature of YM-R281. It uses the difference of two such experiments on paths of unequal or equal lengths. For the large-heat estimate, write
\[
        R=T^r,\quad H=-\sum_e\Delta_e,\quad
        A_s=e^{-sH/2}R e^{-sH/2},\quad Z_j(s)={\rm Tr}\,A_s^j,
\]
\[
        h=e^{-12s},\qquad K(s)=2\log Z_2(s)-\log Z_4(s),\qquad
        C(s)=Z_2(s)Z_6(s)/Z_4(s)^2-1.
\]
Here \(K(0)=K_m\). For \(\ell=\lfloor t^{1/12}\rfloor\), \(t\) sufficiently large, \(r\ge\ell^2\), and \(0<h\le h_0\) with an absolute \(h_0>0\), we get
\[
    \boxed{\quad 0\le K(s)
      \le C\frac{Vh}{t^2}
                \left(\frac{\log\ell}{\ell}+t^2 h^{1/4}\right).
           \quad}                                                   \tag{2}
\]
In fact the leading paired mark can be estimated through fourth moments of the part left after the finite curl projection in YM-R286. The proof uses a spatial comparison on all cubes meeting a test patch and a cancellation of both projected quadratic means.

On the logarithmic inputs \(t\asymp\log M,\ m=LM\) with \(L>0\) fixed along integers \(M\) with \(m=LM\) an even integer and spatial sides \(2m\), (2) implies
\[
   K(s)\longrightarrow0\quad\text{uniformly for}\quad
        \alpha_s=V e^{-12s}/t^2\le t^c,\qquad 0<c<1/12 .
\]
Indeed the second error in (2) is \(Vh^{5/4}\le t^{(2+c)5/4}V^{-1/4}\). This extends the range \(c<1/48\) of YM-R286 in this regime. It still requires \(s\) to grow with the volume. Estimate (2) is not used to assert smallness of (1).

## Labels

**conjectured**. Paper argument for independent review. The identities in Sections 1–3 use only finite transfer and heat calculations. The quantitative comparison from Section 4 onward uses the pressure and projected estimates of YM-R286 with explicit changes for the new graph. No measurements, formal replay or claim of a physical mass gap.

## Evidence

### 1. A graph with two variable joins

Use probability Haar on all links and unit round metrics on the spatial \(SU(2)\) factors. Each ordinary arm of length \(r\) has the usual magnetic half weight at both ends. For intensity \(0<w<1\) write
\[
    \tau(w)=-\tfrac1{12}\log w,\qquad
    B(w)(x,y)=\int\prod_{e=(i,j)} k_{\tau(w)}(x_e,g_i y_e g_j^{-1})\,dg
\]
with \(k_\tau\) the one-link heat kernel. This is the free link heat composed with the site projection, in the notation of YM-R281 now indexed by intensity. Set \(B(0)=1\) as a kernel, so the fields are independent at this join. At \(w=1\) use the site projection as a measure kernel. Between ordinary arms one may just identify the two slices there since the arms are separately site-gauge-invariant. The site action does not discard any spatial center sector.

Fix \(h=e^{-12s}\in(0,1]\). The kernel for a path of \(a\ge1\) arms with ordinary intensity-\(h\) joins in between is
\[
                       R_a=R(B(h)R)^{a-1}.
\]
It is positive semidefinite since it equals \(R^{1/2}(R^{1/2}B(h)R^{1/2})^{a-1}R^{1/2}\), using the positive Wilson transfer of YM-R281. For a pair of paths of lengths \(a,b\) in units of arms, write \(\mathcal R_{ab}=R_a\otimes R_b\). Use another identical pair to close a ring with two variable joins called \(A,B\). With \(x=(x_1,x_2)\) at the incoming end of a join and \(y=(y_1,y_2)\) at its outgoing end, take the kernel
\[
           W_p(x,y)=B(p)(x_1,y_1) B(p)(x_2,y_2)
                          B(h-p)(x_1,y_2)B(h-p)(x_2,y_1),
                      \qquad 0\le p\le h .                         \tag{3}
\]
Every factor uses **its own** site spins. At \(h=1\) a deterministic pairing can occur at an endpoint of this interval, where the complementary factors equal one. Thus the limiting measure never multiplies two diagonal constraints on the same field.

Let \(\mathcal Z_{ab}(p,u)={\rm Tr}(\mathcal R_{ab} W_p\mathcal R_{ab} W_u)\). Denote the normalized positive field law by \(\mathbb P_{ab\mid p,u}\), with \(A\) at \(p\) and \(B\) at \(u\). In expectation formulas the fixed \(h\) is implicit. The kernels \(W_p\) are symmetric in their endpoint pairs. Nonnegative operator spectrum for \(W_p\) is not assumed. Each trace has an integral with the ordinary step variables and the indicated heat factors, all nonnegative. At endpoint constraints the integral is defined by pairing the ordinary arm kernels. These limits are continuous in \(p,u\). In fact a factor with intensity tending to one is an approximate identity followed by the site projection, while its other partners tend uniformly to one. Each endpoint belongs to at most one such singular pair. Thus convergence follows on integrating continuous functions of the endpoints against these independent approximate identities, with smooth ordinary path kernels.

Following the paths around the four corners gives
\[
 \begin{array}{c|c}
     (p,u) & \mathcal Z_{ab}(p,u)\\ \hline
     (h,h) & Z_{2a}(s) Z_{2b}(s)\\
     (0,0) & Z_{a+b}(s)^2\\
     (0,h),(h,0) & Z_{2(a+b)}(s) .
 \end{array}                                                       \tag{4}
\]
Two direct joins close the two paths separately, two switches close two paths of length \(a+b\), and one switch makes a single ring. Each corner ring has the same heat \(B(h)\) at every join, giving \(Z_j(s)\) by cyclicity and the site projection. No change of magnetic endpoint coefficient is involved.

### 2. A local signed mark with integrable endpoints

For \(0<p<h\) the first logarithmic derivative of the unnormalized density at \(A\) is the sum over all its link factors of
\[
      \sigma\, \partial_w\log k_{\tau(w)}(x_e,g_i y_e g_j^{-1}),
        \qquad
        (w,\sigma)=(p,+1)\ \text{on direct pairs},
            \quad (h-p,-1)\ \text{on switched pairs}.                \tag{5}
\]
Here \(x,y\) in one factor denote its particular incoming and outgoing endpoint fields. Hold all raw variables fixed in this derivative. In particular retain the ordinary temporal links of every incident step before forming either force. Integrating them out first can make an apparent force nonlocal. We use the following replacement for a factor with \(w>1/2\), avoiding a singular bound as heat time tends to zero. Leave (5) unchanged for \(w\le1/2\).

For \(w>1/2\) remove that one factor, and write \(\Omega\) for the remaining unnormalized weight. In the fixed left multiplication frames of YM-R276 use instead
\[
        \frac{\sigma}{12w}
          \left\langle\nabla_{x_e}\log\Omega,\
                        {\rm Ad}_{g_i}\nabla_{y_e}\log\Omega\right\rangle .
                                                                    \tag{6}
\]
Only incident factors enter the gradients. For an incoming link this means the last ordinary step and the other heat coupling at the same join. For an outgoing link it means the first ordinary step and the other heat coupling there. No distant normalization or integrated bridge kernel is needed. At \(A\) sum the four signed marks for each of the three outgoing spatial directions based at site \(v\), and call this total \(m^A_{p,v}\). Set \(M^A_p=\sum_v m^A_{p,v}\). Use the same rule for \(B\).

To verify the replacement write \(k=k_{\tau(w)}(x_e,g_i y_e g_j^{-1})\). The derivative is \(\partial_w k=-\Delta_{x_e}k/(12w)\). Simultaneous left translation gives \(D_{x_e}k+{\rm Ad}_{g_i}D_{y_e}k=0\) in the indicated frames. Thus \(-\Delta_{x_e}k\) is the sum of the paired \(x_e\) and rotated \(y_e\) derivatives. Integrating by parts once on each link transfers both derivatives to \(\Omega\). No other factor contains both of these two links. The spins are held fixed in this step. Consequently the two derivatives of \(\Omega\) give its value times the two log gradients in (6), with no mixed log derivative. The same replacement holds for a product with a marked factor at \(B\). Indeed the sets of endpoint links at the two joins are disjoint, and the adjacent ordinary steps used in (6) are distinct at the two ends of a path because \(r\ge2\). They can share an intermediate slice at \(r=2\), but no factor is differentiated at both ends. This proves both the first derivative and the mixed derivative formulas with the stated replacements. The replacements preserve these integrated derivatives. The pointwise scores need not agree.

At \(0<w\le1/2\) the heat time is bounded away from zero. The degree-one eigenvalue on the sphere is three, hence \(k_\tau-1\) and \(\partial_\tau k_\tau\) are \(O(e^{-3\tau})\) there by the differentiated sphere series, with \(k_\tau\) bounded below by a positive constant. This proves an absolute \(C w^{-3/4}\) bound in (5). The first spatial log derivatives of these same heat kernels are uniformly bounded by smoothness on bounded positive time intervals and the differentiated series at infinity. At \(w>1/2\) the other heat coupling has intensity \(h-w<1/2\), so (6) is bounded by \(C(1+t)^2\), since each ordinary log force has norm at most \(3t\) as in YM-R276. Thus
\[
       |m_{p,v}^A|\le C(1+t)^2(1+p^{-3/4}+(h-p)^{-3/4}).             \tag{7}
\]
This bound is independent of the arm lengths and the number of sites. The terms at \(w=1/2\) may use either convention in expectation.

It follows that in the interior of the two parameter intervals
\[
 \begin{split}
        \partial_p\log\mathcal Z_{ab}(p,u)
                &=\mathbb E_{ab\mid p,u} M^A_p,\\
        \partial_p\partial_u\log\mathcal Z_{ab}(p,u)
                &=\operatorname{Cov}_{ab\mid p,u}(M^A_p,M^B_u).          \end{split}     \tag{8}
\]
Indeed let \(S_A,S_B\) denote the raw log scores. The density depends on \(p,u\) through different join factors, so \(\partial_u S_A=0\) at fixed raw variables. Differentiating the normalized first expectation therefore gives \(\mathbb E[S_A S_B]-\mathbb E S_A\,\mathbb E S_B\), the second term coming from the normalizer. For the mixed term replace one score and then the other by the two disjoint integrations by parts above. The separate expectations admit the same replacements individually. No contact variance at a single join occurs. At fixed finite volume differentiation on compact interior intervals is ordinary differentiation of smooth integrals. The first line also holds with the other join fixed at either endpoint by integrating its pairing measure. All endpoint integrations of (8) follow by (7), the product bound in the mixed case, and the continuity already noted. These arguments cover \(h=1\), including the original unmodified partition functions.

### 3. Connected identities and the size of the missing input

Define
\[
    L_{ab}(p,u)=\mathbb E_{ab\mid p,u} m^A_{p,0},\qquad
    D_{ab}(p,u)=\sum_v
             \operatorname{Cov}_{ab\mid p,u}(m^A_{p,0},m^B_{u,v}) .
\]
By spatial translation, (8) has right sides \(V L_{ab}\) and \(V D_{ab}\), respectively. The corner table gives
\[
 \begin{split}
      K(s)&=V\int_0^h L_{11}(p,h)\,dp\\
           &=\frac V2\int_0^h (L_{11}(p,h)-L_{11}(p,0))\,dp\\
           &=\frac V2\int_0^h\int_0^h D_{11}(p,u)\,du\,dp,           \end{split}     \tag{9}
\]
since the integral at \(u=0\) has value \(-K(s)\) after multiplication by \(V\). For the curvature,
\[
 \begin{split}
       \log(1+C(s))
           &=V\int_0^h (L_{13}(p,h)-L_{22}(p,h))\,dp\\
           &=V\int_0^h\int_0^h
                         (D_{13}(p,u)-D_{22}(p,u))\,du\,dp .         \end{split}     \tag{10}
\]
Indeed both graphs have the same \((0,h)\) corner \(Z_8\) and the same \((0,0)\) corner \(Z_4^2\). Their \((h,h)\) corners differ by the desired ratio. The other mixed corners also agree. No contact or lower-period term is lost in (10).

There is a useful positivity on the diagonal. For an interior \(p\), set
\[
        F_p=\mathcal R_{ab}^{1/2}W_p\mathcal R_{ab}^{1/2},
              \qquad f_p=F_p/\|F_p\|_{\rm HS}.
\]
The Gram kernel is \(\mathcal Z_{ab}(p,u)=\langle F_p,F_u\rangle_{\rm HS}\) by symmetry. Its mixed log derivative on the diagonal is \(\|f_p'\|_{\rm HS}^2=V D_{ab}(p,p)\), by differentiating the normalized pairing. This does not assert a pointwise sign away from the diagonal. For \(a=b=1\), the angle between the two endpoint directions is \(\arccos e^{-K(s)}\) by (4). Thus
\[
               \arccos e^{-K(s)}
                   \le\int_0^h\sqrt{V D_{11}(p,p)}\,dp.              \tag{11}
\]
For the endpoint passage one can first take interior parameters tending to the two ends. The endpoint pairings and norms converge by continuity of the kernel \(\mathcal Z\). The integrand has an integrable bound by (7) at each fixed volume. The angle of a unit-vector curve is at most the integrated norm of its derivative, by the triangle inequality for spherical angle and short chords.

Equations (1) and (9) use an ordinary partition cost at \(h=1\). For any fixed \(0<h\le1\), the same integrated signed difference of one-site means at the two opposite pairings must be less than \(1/(10V)\) for \(K(s)<1/20\). For \(V=(2m)^3\) this is a power \(m^{-3}\) with a specified coefficient. If one uses instead a bound uniform over the two local sites on each opposite connected covariance in (9), without exploiting their signs or their displacement, it suffices at \(h=1\) that
\[
 \int_0^1\int_0^1\sup_v
   |\operatorname{Cov}_{11\mid p,u}(m^A_{p,0},m^B_{u,v})|\,du\,dp
                 <1/(10V^2)=1/(640m^6).
\]
In particular \(o(m^{-6})\) suffices eventually. This distinction follows from the second spatial sum in \(D\). There is no such power inferred from (7).

The two separated switches differ from the single endpoint comparison of YM-R13, the open-ratio stages of YM-R58 and YM-R66, and the activation event of YM-R171. The present identity integrates a **connected** response between opposite joins without an open reference ratio or a sheet-switchability hypothesis. The mixed log derivative in YM-R276 acts on two single heat layers along the path in heat time. Here each joining operation uses four positive heat layers with two opposite pairings. In YM-R278 ordinary electric coefficients vary on two layers. All original Wilson steps in the present identities keep their common coupling. As in YM-R282, positivity by itself gives no separation of bounded-region observation laws. The local version of (6) uses the finite incidence of the actual ordinary step.

### 4. Cancellation in the small-intensity mark

We turn to the quantitative bound (2), which uses sufficiently small \(h\). In estimates of the **mean** of the mark we can integrate all site spins at the variable join first. The resulting signed total is \(\partial_p\log W_p\). Uniformly in the fields and volume, for \(0<w\le h_0\) we claim
\[
       \partial_w\log B(w)(x,y)
                =\sum_f \chi_f(x)\chi_f(y)+O(V w^{1/4}),           \tag{12}
\]
where \(f\) runs over the \(3V\) elementary spatial squares and \(\chi_f(x)={\rm Tr}(U_f(x))\) is the real unnormalized character.

Here is a direct analytic justification of the differentiated error. Put \(z=w^{1/12}\) and write the one-link heat as the series with \(l\)-th spherical projection coefficient \(z^{l(l+2)}\). It is holomorphic for \(|z|<1\), with the nonconstant part bounded by \(C_0 |z|^3\) for \(|z|\le1/2\), since the projection kernels are bounded by \((l+1)^2\). Take an absolute radius \(a\le1/2\) so \(72 C_0 a^3\le1/2\). The site-averaged product has an analytic log from zero of modulus at most \(CV\) on \(|z|\le a\). Indeed expand over selected edges with their nonconstant heat factors. A leaf vanishes by integration of its site spin. The remaining components are vertex-disjoint, each with at most as many vertices as edges, at least four edges, and modulus bounded by \((C_0 |z|^3)^j\) at size \(j\). There are at most \(6^{2j}\) connected edge sets through a vertex by tracing their doubled edges. The deletion induction of YM-R281 Section 3 then bounds every single vertex partition ratio within \(1/2\) of one. Explicitly, the components using that vertex cost at most \(\sum_{j\ge4}(72C_0|z|^3)^j\) in the ratio by the preceding deletion bounds on their remaining vertices. Summing the analytic logs of the deletion ratios gives the asserted bound, with the real log on the positive real interval.

The first nonconstant degree is twelve. It comes from four degree-one harmonics around an elementary square. Their product projection followed by the site projection has rank one on that square, with unit vector \(\chi_f\). In fact a tree gauge leaves one chord, and the only conjugation-invariant linear coordinate on it is a multiple of its real part. The trace belongs to the original degree-one space on every edge, and has squared norm one by Haar integration. No powers thirteen or fourteen occur, since another edge adds at least three powers, and raising one harmonic degree adds at least five. The log has the same coefficients through degree fourteen. Cauchy estimates at \(a\) and termwise differentiation give an error \(O(V z^{14})\) in the \(z\) derivative at \(0<z\le a/2\), hence \(O(Vw^{1/4})\) in (12). Decrease \(h_0\) if necessary so \(h_0\le(a/2)^{12}\) and every heat in use is in the large-time range of YM-R281.

At join \(A\) write \(p_f(x)=1-\chi_f(x)/2\) for the price, distinct from the intensity \(p\). Since the two pairs of direct factors gain intensity at the same rate as the two switched pairs lose it, (12) gives
\[
       \partial_p\log W_p
           =4\sum_f (p_f(x_1)-p_f(x_2))(p_f(y_1)-p_f(y_2))
                       + O(V h^{1/4}) .                             \tag{13}
\]
This cancellation removes all constant and one-sided terms of degree twelve before taking expectations. The two occurrences of each pricing function on a given side involve the same physical orientation and coordinate.

### 5. The endpoint estimates on the switched graph

For the rest take \(\ell=\lfloor t^{1/12}\rfloor\) large and \(r\ge\ell^2\). The graphs for \((a,b)=(1,1),(1,3),(2,2)\) contain at most eight ordinary arms, with at most two heat factors at an endpoint. In (13) the four adjacent endpoints belong to four distinct arms. We explain carefully the estimates from YM-R286 that apply to these graphs when \(0<h\le h_0\). All fields other than ordinary temporal links at incident steps can be kept in their original gauges, with each seam spin field integrated or explicitly retained as specified.

For a selected arm let \(S_{0:k}\) be the sum of the first \(k\) step prices inward from its selected end, with magnetic half weights at the two ends of this interval. Denote a step's prices collectively by the exponent \(e^{-tL}\), before integrating its temporal links. For \(0<\gamma\le1/2\),
\[
   \frac1{V\ell}\log\mathbb E e^{\gamma t S_{0:\ell}}
                 \le\tfrac92\log\frac1{1-\gamma}
                                       + C\frac{\log\ell}{\ell}.    \tag{14}
\]
To see this the ordinary arm pressure comparison of YM-R286 (6)–(7) is unchanged. Since the bounded number of added spin factors each lie between \(2^{-3V}\) and \(2^{3V}\), removing them in numerator and denominator costs at most \(e^{CV}\). All other open arms then cancel. As in YM-R286 (10) the remaining ratio is bounded by
\[
         \|T_{(1-\gamma)t}^{\ell}1\|_\infty
                              \langle1,T_t^r1\rangle^{-\ell/r}.
\]
This follows from the nonnegative spectral measure at the constant vector and the positivity of the ordinary kernel. The common bulk constants cancel as there. With \(k=1\) and \(\gamma=1/2\) the simpler log bound \(CV\) follows by dropping the magnetic prices of the softened step and using the same untilted lower bound. All added heat parameters stay fixed in these comparisons, including a zero intensity representing a constant factor.

Assign the first \(k\) steps among spatial cubes, giving each cube \(c\) one quarter of the magnetic prices on its faces at each neighboring time and one quarter of the electric prices based on its edges in each step. Denote the resulting assignment by \(M_c\). Thus \(S_{0:k}=\sum_c M_c\). For **any** deterministic set \(D\) of spatial cubes the repetition bound is
\[
  \log\mathbb E\exp\left(\gamma t\sum_{c\in D}M_c\right)
          \le \frac{|D|}{V}\log\mathbb E e^{\gamma t S_{0:k}}.       \tag{15}
\]
Indeed in a spatial slab each heat factor crossing an edge is
\(k_\tau(x_e,g_i y_e g_j^{-1})=k_\tau(g_i,x_e g_j y_e^{-1})\).
At identity crossing links this gives the positive semidefinite heat kernel on its own site spins. With two neighbors the same endpoint rotation acts on both incident spins. This still defines a group action. Each spin transforms by left and right multiplication by the rotations at its two adjacent endpoints, so the tensor product of spin kernels commutes with the simultaneous action on two planes. The remaining crossing kernels are the positive exponential tensors of ordinary plaquettes with nonnegative coefficients. Integrating all ordinary spatial crossing links composes with the commuting site projection. The internal slab multipliers on the two planes agree because each cube's face and edge assignments have the same pattern on its two sides, and the other internal interactions split equally. This verifies the same positive slab condition as in YM-R286 Section 4. Schatten Hölder around each spatial direction and repetition of its slab pattern fix the three cube coordinates in succession. The uniform softened pattern then has weight \(|D|/V\), giving (15). This is why using independent heat factors in (3) is useful.

In particular the estimates \(\|t p_f\|_{L^j}\le C_j\ell\) on the first \(\ell\) layers and \(\|t p_f\|_{L^j}\le C_j\) on the first layer follow for every fixed finite \(j\), by taking one incident cube at \(\gamma=1/2\) and integrating the exponential tail. The bounds hold also for either orientation of an arm.

For use in the next section we recall the finite curl estimates and their dependence on the law. At the four matched endpoint faces use four patches of \(\ell^3\) spatial sites and depths \(0,\ldots,\ell\), each centered spatially at its test face and oriented inward. Use the direct sum of the weighted face spaces, with weights \(w_f=1/2\) for magnetic faces at either end of a patch and one elsewhere. The test links may not be tangent to the lateral sides or the top at depth \(\ell\). They may be on the true bottom boundary. Let \(\Pi\) be the weighted projection onto the range of the curl on these test links, \(P=I-\Pi\). The dimension on each patch, with three colors, is
\[
                              d=9\ell(\ell-1)(\ell-2)^2 .
\]
For the full slab operator and the matching endpoint convention see YM-R303 (1)–(4). Its cube assignments and independently integrated spin variables are the ones used here.

The curl has a right inverse on its range of norm \(C\ell\). Indeed set the temporal component of a test field to zero by subtracting the gradient of the negative sum of its remaining temporal entries up to the top. The potential vanishes on the top and sides. The spatial entries of the resulting representative are determined by summing the electric curls down from the zero top entries, giving the dimension count and inverse bound.

Transport on an ordered coordinate tree from the lower corner of each patch. Let \(X_f=\sqrt t\,{\rm Im}\widehat U_f\) and \(a_e=\sqrt t\,{\rm Im}\widehat U_e\) be the face and link variables in that frame. Put \(G=\Pi X,\ U=P X\). For the full box curl \(d_B\), write \(X=d_B a+\xi\). The estimates we use, with \(e_\ell=\ell^5/\sqrt t\le1/\ell\), are
\[
 \begin{split}
   \big\|\|\xi\|_w\big\|_{L^4}&\le C e_\ell,\\
   -t^{-1/2}\partial_z\log w_{\rm law}
                 &= G(h')+O_{L^j}(e_\ell),\\
    t^{-1/2}\partial_z X&=h'+\mathcal E,\qquad
                         \big\|\|\mathcal E\|_w\big\|_{L^j}\le C_j e_\ell .
 \end{split}                                                       \tag{16}
\]
Here \(h'\) is any deterministic allowed curl of weighted norm at most two, \(z\) its right-inverse test field, and \(G(h')=\langle X,h'\rangle_w\). The derivative \(\partial_z\) combines the left-multiplication link derivatives in the transported frame with the coefficients of \(z\), and \(w_{\rm law}\) is the full unnormalized density. The order \(j\ge2\) is fixed.

For precision, the same counting as in YM-R286 Sections 5–6 proves (16) on these patches. The single-face chord distances in any fixed moment are \(O(\sqrt{\ell/t})\), and each ordered link closure uses at most \(C\ell\) swaps, so the hatted link distances are \(O(\ell^{3/2}/\sqrt t)\). Products of two deviations in a face cost \(O(\ell^3/\sqrt t)\) after scaling, using eighth moments for the fourth-moment claim. Summing in squared norm over \(O(\ell^4)\) entries proves the first line. Each transported link derivative has zero Haar divergence since the ordered path to its tail excludes that link. Differentiating a face inserts the color with the incidence sign up to an error of \(O_{L^j}(\ell^{3/2}/\sqrt t)\) after removing the scale of \(X\). A derivative through a face's base path gives a commutator of size bounded by twice the face chord. There are \(O(\ell^5)\) possible nonzero matrix entries including these paths. Thus the error matrix has Frobenius norm \(O_{L^j}(\ell^4/\sqrt t)\). Multiplying by \(z\), whose norm is at most \(C\ell\), gives the last line of (16). In the action derivative each incident price gives error \(O_{L^j}(\ell^2/\sqrt t)\) after scaling, by pairing the face deviation with the differentiated product. The spin or integrated seam log derivatives at one endpoint link are bounded since there are at most two such factors and all heat times are at least \(s_0\). Summing using \(\|z\|_1\le C\ell^3\) proves the second line. All four patches have disjoint physical variables. The boundary interactions affect their density, but do not identify their links at these positive heat times.

We record two consequences. First \(G(h')\) has bounded moments of every fixed order. In fact integration by parts with \(G(h')^{j-1}\) for even \(j\) gives
\[
       M^j\le(j-1)(4+C_j e_\ell)M^{j-2}+C_j e_\ell M^{j-1},
                         \qquad M=\|G(h')\|_{L^j},
\]
by (16). Dividing when \(M>0\) proves the bound. Inserting one or three linear projected tests instead proves
\[
   \mathbb E G(h_1)G(h_2)=\langle h_1,h_2\rangle_w+O(e_\ell),
\]
\[
   \mathbb E\prod_{i=1}^4G(h_i)
      =\sum_{\rm pairings}\langle h_i,h_j\rangle_w
                       \langle h_k,h_l\rangle_w+O(e_\ell)           \tag{17}
\]
for such tests. Second, the last line of (16) yields
\[
                     t^{-1/2}\partial_z U=P\mathcal E .
\]
In particular **every scalar residual coordinate has derivative of order \(e_\ell\)** in these variations. At the chosen boundary faces \(X_f\) has bounded moments of every fixed order by the one-layer bound. Hence so does \(U_f=X_f-G_f\), since the scalar tests for \(G_f\) have norm at most \(\sqrt2\).

### 6. Fourth moments of the residual at the seam

The pressure comparison controls the fourth moment at the scale
\[
           \mathbb E|U_f|^4\le C\frac{\log\ell}{\ell}
                     \qquad\text{at its central bottom face } f .   \tag{18}
\]
We prove this using (14) on an entire patch.

Let \(D\) contain all spatial cubes incident to any face or spatial edge of the spatial patch. There are at most \((\ell+1)^3\) cubes since their lower coordinates lie between minus one and the final vertex in each direction relative to the patch. With \(k=\ell\), the nonnegative sum \(\sum_{c\in D}M_c\) covers every contribution to the patch action with its required weight, including the two half weights. Since \(|X_f|^2\le 2t p_f\),
\[
                        \|X\|_w^2\le2t\sum_{c\in D}M_c
\]
on this patch alone. Write \(b_\ell=(\log\ell)/\ell\). From (14) and (15) we deduce
\[
   \log\mathbb E\exp\big(\tfrac\gamma2(\|X\|_w^2-d)\big)
                          \le C\ell^4(\gamma^2+b_\ell),
                               \qquad 0<\gamma\le1/2 .             \tag{19}
\]
In fact the linear part of the upper bound from (14) is
\((9/2)|D|\ell\,\gamma\), and \(9|D|\ell-d\le C\ell^3\). Thus \(C\gamma\ell^3\le C\ell^4 b_\ell\) for large \(\ell\). The remaining part of the logarithm satisfies \(\log(1/(1-\gamma))-\gamma\le C\gamma^2\).

Take \(\gamma=\sqrt{b_\ell}\) in (19), for large \(\ell\). For \(x\ge C'\sqrt{b_\ell}\) with \(C'\) sufficiently large, the probability of \(\|X\|_w^2-d\ge x\ell^4\) is at most \(\exp(-x\ell^4\sqrt{b_\ell}/4)\). Below this threshold use probability one, which contributes \(O(b_\ell)\) to the squared positive excess normalized by \(\ell^8\). The remaining integral is bounded by \(C/(\ell^8 b_\ell)\) on that scale. Integrating the positive tail against \(2x\,dx\) gives
\[
           \mathbb E[(\|X\|_w^2-d)_+^2]\le C\ell^8 b_\ell .
\]
For the projected part, apply (17) to an orthonormal basis of the range on this patch and sum. The mean of \(\|G\|_w^2\) is \(d+O(d e_\ell)\) and its second moment is \(d^2+2d+O(d^2 e_\ell)\). Therefore
\[
          \mathbb E[(\|G\|_w^2-d)^2]\le C(d+d^2 e_\ell)
                                            \le C\ell^8 b_\ell .
\]
Here \(d\le C\ell^4\) and \(e_\ell\le C/\ell\) by the floor choice, so \(d^2e_\ell\le C\ell^7\le C\ell^8 b_\ell\). Orthogonality gives \(\|U\|_w^2=\|X\|_w^2-\|G\|_w^2\), bounded by the positive part of the first excess plus the absolute value of the second. We have proved
\[
                            \mathbb E\|U\|_w^4\le C\ell^8 b_\ell .   \tag{20}
\]

For the pointwise conclusion, write \(U=v+P\xi\) with \(v=P d_B a\). This \(v\) is a difference of exact curls on the box. It is closed there and has zero weighted curl adjoint against the allowed links. Reflect it across the plane of depth zero, evenly on spatial faces and oddly on mixed faces, using lower depth \(-j-1\) for the reflection of a mixed face of depth \(j\). On a central box about the target, separated from the lateral and reflected top boundaries by a fixed fraction of \(\ell\), the extension is closed and has zero ordinary adjoint. Closure follows on each side. The ordinary adjoint test is twice the weighted test against the symmetrized link field, with the fixed-plane factor compensated by the weight \(1/2\). The sum of the two adjacent exterior Laplacian terms is the scalar lattice Laplacian componentwise, so the reflected components are harmonic there.

The central bound of YM-R286 (18) gives
\[
                               |v_f|\le C\ell^{-2}\|v\|_w .
\]
One proof is to sum the harmonic equation against a cutoff squared times the component. The edge identity
\[
   (u_x-u_y)(\chi_x^2u_x-\chi_y^2u_y)
        =(\chi_xu_x-\chi_yu_y)^2-u_xu_y(\chi_x-\chi_y)^2
\]
gives a first difference bound by \(C\ell^{-1}\|u\|_2\) in a smaller box. Iterate through order three on nested boxes and multiply by a final smooth cutoff scaled by \(\ell\). With \(\omega=\sum_\mu|e^{ik_\mu}-1|^2\), Parseval bounds \(\int(1+\ell^2\omega)^3|\widehat{\chi u}|^2\) by \(C\|u\|_2^2\). The integral of \((1+\ell^2\omega)^{-3}\) is \(O(\ell^{-4})\) in four dimensions. Fourier inversion and Cauchy–Schwarz give the stated bound. The reflected norm in this region is controlled by the weighted box norm. The calculation is deterministic, so it can be raised to the fourth power before taking expectations.

By (16) and (20), \(\big\|\|v\|_w\big\|_{L^4}\le C(\ell^2 b_\ell^{1/4}+e_\ell)\). Each coordinate of \(P\xi\) has fourth norm at most \(C e_\ell\). The last two bounds prove (18).

### 7. Removing the two projected means

For a scalar boundary index \(i\) write \(h_i=\Pi(\delta_i/w_i)\), of norm at most \(\sqrt2\) and supported in its own patch. Then \(G_i=G(h_i)\). For any quadratic test \(Z\) made from \(X,U,G\) at the target face of a **different** patch, variation by the right inverse of \(h_i\) acts only in the first patch and leaves \(Z\) unchanged. Thus by (16),
\[
 \begin{split}
      \mathbb E[G_i^2 Z]&=\|h_i\|_w^2\,\mathbb E Z+O(e_\ell),\\
      \mathbb E[G_i U_i Z]&=O(e_\ell).
 \end{split}                                                       \tag{21}
\]
For the first apply integration by parts with test \(G_i Z\). For the second use \(U_i Z\), whose derivative after scaling is small by the projection identity following (17). The score errors are bounded by Hölder with the uniform boundary moments. The matched quadratic differences below also have these bounded moments uniformly in the intermediate intensity, by the triangle inequality for a fixed number of terms. No claim of conditional independence between the patches is needed.

For a matched pair of faces \(f,g\) in distinct patches, (21) implies
\[
       \mathbb E[|X_f|^2 Z]
           =a_f\,\mathbb E Z+\mathbb E[|U_f|^2 Z]+O(e_\ell),
                 \qquad a_f=\sum_{i\text{ at }f}\|h_i\|_w^2 ,
\]
where \(Z\) is a quadratic at \(g\). The three-color sum \(a_f\) is identical on all four copies of the patch because their deterministic geometry and metric agree. Orient each arm inward at its own end. The spatial face and its location in the box are the same on all copies.

For shortness write \(X_{x_j}\) for the three-component curvature of the selected face on field \(x_j\), and similarly for \(y_j\) and \(U\). Subtracting on the two \(x\) copies removes the common \(a_f\). Subtracting on the two \(y\) copies removes the second common value, this time with tests in \(U\) on the \(x\) patches. Hence
\[
 \begin{split}
 &\mathbb E[(|X_{x_1}|^2-|X_{x_2}|^2)(|X_{y_1}|^2-|X_{y_2}|^2)]\\
 &\hspace{5mm}=
    \mathbb E[(|U_{x_1}|^2-|U_{x_2}|^2)(|U_{y_1}|^2-|U_{y_2}|^2)]
                                                     +O(e_\ell).
 \end{split}
\]
By (18) and Cauchy–Schwarz this is \(O(b_\ell)\). The identity \(2t p_f=|X_f|^2+t p_f^2\) and the uniform first-layer moments show that replacing \(2t p_f\) by \(|X_f|^2\) costs \(O(1/t)\) in second norm. We conclude
\[
   \left|\mathbb E\big[
       (p_f(x_1)-p_f(x_2))(p_f(y_1)-p_f(y_2))\big]\right|
                             \le C b_\ell/t^2 .                     \tag{22}
\]
This bound is uniform over the two parameters and over the three graphs, including the choices of the opposite endpoint \(u=0,h\) for \(h\le h_0\). It estimates a signed product. An absolute value inside its expectation would not allow the two cancellations.

There are \(3V\) faces in (13), so (22) and the integrated-spin first derivative formula give
\[
           |\partial_p\log\mathcal Z_{ab}(p,u)|
                       \le C V(b_\ell/t^2+h^{1/4}) .
\]
Integration in the first line of (9) proves (2). The same bound up to a fixed factor applies to (10). Also, for \(N(s)=Z_2(s)/\|A_s\|_{\rm op}^2\), we have \(\log N(s)\le K(s)\) by \(Z_4(s)\le\|A_s\|_{\rm op}^2 Z_2(s)\). This proof uses the original rate estimates of YM-R286 and needs no sharpening of its time determinants.

### 8. The remaining scale

For a fixed \(s\), the factor \(Vh\) grows as the spatial volume. On \(t\asymp\log M\) any fixed inverse power of \(t\) in a site estimate falls short of \(1/V\). Moreover (13) itself has a higher-harmonic remainder that is only small with \(h\), so improving the estimate on its leading square alone cannot establish the fixed-\(s\) conclusion. The exact identity (9) still has a potentially stronger difference of responses to distant pairing conditions. The proof of (2) bounded the two means separately and did not use that further cancellation.

## Not done / not checked

GAP: The control of (1) with coefficient \(1/(10V)\) or of the signed difference in (10) uniformly through the relevant crossing is open. The integrated covariance in (9) has no same-join contact, but an unscaled local variance bound gives no required volume gain. A proof of a seed on the physical sequence, continuum construction and a physical gap are absent.

## Resume here

Compare the first join under the two remote pairings at identical intensity. The one-site responses have the same local formula, even at \(h=1\) with the split derivative. Seek a decay estimate for their difference after integrating the intensity, retaining the spatial sum and its signs.
