# YM-SEED71qvzxpn. A subexponential short-start test from a far-pair lower bound

## Result and status

Use the ordinary SU(2) Wilson transfer T with probability Haar and half magnetic weights. Put \(V=(2m)^3,\ t=\beta,\ \log m\asymp t\to\infty\),
\(H=\operatorname{Tr}T^{2m}/(\operatorname{Tr}T^m)^2\). Take
\[
       b=\lfloor t^{1/500}\rfloor,\qquad L=\lfloor t^{1/100}\rfloor,
                  \qquad D=\lfloor t^{6/5}\rfloor .
\]
On two independent ordinary m-rings read pairs of slices \(x_i,y_i\), \(i=1,2\), at the ends of an arc of length \(m-b\). Compute only the kernel \(T^b\), with four assignments of its two pins. Define
\[
  W=\frac{T^b(y_1,x_2)T^b(y_2,x_1)}
           {T^b(y_1,x_1)T^b(y_2,x_2)},\qquad B=\exp(V t^{-1/600}).
\]
Under the placement hypothesis in §1, for every fixed P and sufficiently large t,
\[
           \boxed{\quad
        (1-O_P(t^{-P}))H\le E_{\rm short}\min(W,B)\le H .\quad}   \tag{1}
\]
The required number of independent pairs for fixed absolute accuracy and confidence and the arithmetic cost **after those starts are supplied** have logarithms \(O(Vt^{-1/600})=o(V)\). The second moment of the score is at most B, with no denominator moment assumption. In particular for this route the log cost does not need to be of order V even though the conditional particle test in PM encounters an extensive cost at fixed b. Here the proposal itself is the true short law and the length b grows.

**Conjectured** paper deduction. The deterministic statement in §§2–5 uses only the displayed geometric condition on the endpoint arrays. For (1) on actual rings we use **Source-claims** OH §§1–3 and MA appendix (A5)–(A6), including their dependencies. We isolate exactly which placement estimate suffices. Neither a cheap source of independent ordinary short rings nor a physical lower bound on the mean in (1) follows from the result. No unproved transfer-matrix gap is assumed. This is a finite statistical test, at an asymptotic cost that is still prohibitive.

**Evidence.**

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
git ls-tree -r --name-only 2840662e4 "$N" | grep -E 'SEED71qvzx(ma-appendix|oh-|pl-|pm-)|SEED71qvzf-|R13-replica'
~~~

## 1. The precise placement needed

Partition the three spatial periods into intervals of lengths between \(D/2\) and D, then subdivide each into intervals of lengths between L and \(2L\), with integer rounding. Call the two grids large and small. The following single-box estimate suffices. For each prescribed P, on an **ordinary joined** \(2m\)-ring, a specified large spatial box at a specified time admits a site gauge with
\[
                    |U_e-1|\le C_P(\log t)^{C_P}/\sqrt t           \tag{2}
\]
on every internal spatial edge except on an event of probability \(O_P(t^{-P})\). The exceptional event is for the box as a whole. This is a hypothesis on the true field, not on a proposal or on every exterior condition.

To obtain this from OH take its reference torus of periods \(2D\) at fixed exponent \(6/5\). The good representatives in OH (3)–(4) have constant angles \(O(1/D)\) and deviations of order at most \(C_P\log t/\sqrt t\). On every lifted box of side at most D, wrapping signs can be undone by site gauges. Hence failure of (2) is a local event on a D-cube with arbitrary polynomial smallness at each translated and reflected placement on that reference torus. The pressure conclusion OH (1) on periods in \([2D,4D]\) gives the \(O(\log t)\) total pressure discrepancy in MA (A5), since \(s_D\le2D\). MA (A6) transfers the event to the stated large periods with a fixed power loss. Its supporting proof permits shared boundary links and does not require a union over all translations on the large lattice.

For any two prescribed endpoint slices drawn from the joined law, mark a large box bad if it fails (2) for either slice. By linearity of expectation and Markov, outside \(O_P(t^{-P})\) probability the total fraction of vertices in bad boxes is at most \(t^{-2}\), by applying (2) at a higher confidence first. No independence of boxes or slices is used. Apply separate gauges on all large boxes of each endpoint, doing nothing in bad boxes. Such a site gauge on the whole spatial torus is allowed by separate gauge invariance of the transfer kernel. Links crossing the **large** box boundaries can be arbitrary. Write \(O_{\log}\) for a bound allowing fixed powers of \(\log t\), with constants depending on the prescribed confidence. We will show for any two spatial arrays x and y satisfying this deterministic condition that
\[
  -\log\frac{T^b(x,y)}{\sqrt{T^b(x,x)T^b(y,y)}}
       \le O_{\log}\left(V[b^{-1}+b^2/L+bt/D+b/t]\right).         \tag{3}
\]
The quotient is in \((0,1]\) by positivity and Cauchy. In particular the right side is \(o(Vt^{-1/600})\).

## 2. A small spatial box with open time

Fix one good small box with v vertices. Use the transfer on its internal spatial edges only, with free spatial boundaries and the b time steps from x to y. The two pins already satisfy (2) on this box. Write their logarithms in units \(1/\sqrt t\) as X and Y, with maximum norm \(O_{\log}(1)\). Half magnetic endpoint factors will be retained. All links and temporal rungs in this section are internal to this spatial box, including boundary vertices.

Fix time gauge on the b-step slab as follows. At levels \(1,\ldots,b-1\) integrate out the site rotations making every temporal rung before the last step equal to one, with the frame at each endpoint held fixed. Use independent Haar interior frames to restore the links later. The remaining temporal variables are \(G_x\) for all spatial sites of this box (the subscript in this section is a site). Write
\[
          G_x=\exp(g_x/\sqrt t)\,u,\quad g_o=0,\quad u=G_o
\]
with fixed root o. The variables are independent Haar before the action, in u and the relative group elements. This decomposition follows by multiplying the temporal links successively at every site and translating each interior spatial link in its two endpoint frames. Thus the Haar restoration variables are independent of the time-gauge variables under the box integrand. No endpoint gauge integral is discarded.

Let \(X_j\) be the scaled logs of interior spatial links and put \(X_0=X,\ X_b=Y_u=\operatorname{Ad}_uY\). For a real spatial edge array write \(\|d_1 X_j\|\) for the Euclidean norm of its oriented spatial curls. The linearized action is
\[
 E_0=\frac12\sum_{j=0}^{b-1}\|X_j-X_{j+1}+1_{\{j=b-1\}}d_0g\|^2
                +\frac12\sum_{j=0}^b{}'\|d_1 X_j\|^2,           \tag{4}
\]
where the prime puts half weight at the two endpoints and \(d_0g\) is the vertex gradient. In the true energy E the final electric product has factors with logs \(X_{b-1,e},g_{\rm head},-Y_{u,e},-g_{\rm tail}\) in that order. All norms count three colors.

At fixed u the integral of the true weight is within a factor \(e^{o(1)}\) of the Gaussian integral in (4) with Lebesgue variables for \(X_1,\ldots,X_{b-1},g_{\ne o}\) and their constant Haar densities at zero. We give the estimates since the endpoints are now pinned. At either energy, the earlier electric faces along a time column bound each interior scaled log by \(C(O_{\log}(1)+ b\sqrt E)\), or the same with \(E_0\). For E use the chord triangle inequality on the group and the shortest-log bound. Along each edge the last electric product then bounds the relative chord of the two G's in scaled units by \(C(O_{\log}(1)+b\sqrt E)\). A path to the root has length \(O(L)\). Hence
\[
                 \max(|g|,|X_j|)\le
                      CL(O_{\log}(1)+b\sqrt E)
\]
and likewise for the linear energy, with no restriction on u.

Use a common maximum cutoff \(L^5\). Outside it the energy is at least \(c L^8/b^2\), much larger than \(bL^3\) times any fixed power of \(\log t\). For the true integral use Haar mass one. For the Gaussian use the bound just proved and dimension \(O(bL^3)\) to bound the half-energy integral by \(\exp(O_{\log}(bL^3))\), by radial integration with the maximum norm. Both full integrals are at least \(\exp(-O_{\log}(bL^3))\) by taking the free scaled variables in the unit balls. Inside the cutoff, the log error including the Haar densities is at most
\[
              C bL^3(L^{15}/\sqrt t+L^{10}/t)=o(1).
\]
These statements give the claimed comparison with constants uniform over the allowed endpoints. We also use its pointwise lower comparison on subsets of the cutoff region.

## 3. Gaussian comparison with boundary restrictions

Let P be orthogonal projection onto spatial gradients and \(Q=I-P\). After integration of interior \(X_j\)'s the endpoint-dependent energy at fixed g is a sum of two terms. The gradient part is
\[
                    \frac{1}{2b}\|P(X-Y_u)+d_0 g\|^2 .           \tag{5}
\]
Indeed interpolate linearly to the shifted final gradient endpoint. On the transverse space \(d_1^*d_1\) is positive, and the g term disappears. For a transverse mode of eigenvalue \(\lambda\) put \(\cosh\omega=1+\lambda/2\). The scalar endpoint kernel has form
\[
           C_\lambda\exp[-a_\lambda(s^2+t'^2)/2
                                      +c_\lambda st'],\qquad
                 c_\lambda=\sinh\omega/\sinh(b\omega)\le1/b .
\]
Here \(t'\) denotes an endpoint value. Solve the interior recurrence with values s and \(t'\), obtaining the mean at j
\[
      \frac{\sinh((b-j)\omega)}{\sinh(b\omega)}s+
                       \frac{\sinh(j\omega)}{\sinh(b\omega)}t' .
\]
Differentiating the minimized action at the left endpoint gives the indicated cross coefficient from j equal to one. The endpoint half magnetic terms do not affect it. The Gaussian determinant is independent of the endpoints.

Write \(G(X,Y_u)\) for the full linear integral at u, including the integral of (5) in g and the constant density factors. Because \(d_0\) maps root-pinned g bijectively onto the gradients, the latter integral is independent of the endpoints. The transverse coefficients act equally on all colors. Consequently
\[
  G(X,Y_u)\ge
      \sqrt{G(X,X)G(Y,Y)}
           \exp[-\|Q(X-Y_u)\|^2/(2b)],
         \qquad G(X,X_u)\le G(X,X).                              \tag{6}
\]
In particular the actual free-box diagonal kernels are at most \(e^{o(1)}G(X,X)\) and \(e^{o(1)}G(Y,Y)\), even after averaging u. The comparison in (6) is uniform in u.

We need a lower integral with small boundary links. In (5) restrict g to typical **centered** fluctuations with density proportional to \(\exp(-\|d_0 g\|^2/(2b))\). This is a change of the integration region and estimate, not a statement about the original mean. Each component has variance at most Cb. Indeed the variance divided by b equals the squared inverse-gradient norm for the difference of evaluations at x and o. In the vertex basis of PL §3 this is at most \((C/v)\sum_{p\ne0}\lambda_p^{-1}\le C'\) by the normalized cosine bound \(C/\sqrt v\) and dimension three. A symmetric restriction
\(\|g\|_\infty\le C\sqrt b\log t\) has centered mass at least \(3/4\) for large t. The exponential of the linear term in g in (5) averages at least one on that restriction by sign symmetry. Its cost relative to the unrestricted translated integral is therefore at most the factor
\[
                      \tfrac43\exp(\|P(X-Y_u)\|^2/(2b))
\]
in the denominator of the lower bound.

Conditional on any g in the restriction, each interior link variable has Gaussian variance at most b per component. This follows by omitting the nonnegative spatial quadratic forms in the conditional Hessian with fixed temporal endpoints, leaving the one-dimensional bridge. Also the maximum of the conditional mean is \(O_{\log}(\sqrt b)\). Here are details of this maximum-norm assertion.

* The spatial gradient projection has maximum-norm operator bound \(C(1+\log L)\). Extend the vertex coordinates evenly across the half-grid planes at both ends of each path. Extend an edge component oddly in its own direction, with zero on the two reflection planes, and evenly in the transverse directions. Products of the cosine vertex modes and the corresponding sine gradient modes give the original gradient projection by restriction of the periodic one on side lengths \(2L_i\). Equivalently gradient and divergence intertwine these extensions, with the zero mode set to zero for the projection. Its periodic symbol is \(z z^*/|z|^2\), \(z_i=e^{ip_i}-1\), away from zero. A smooth annular piece at scale s has derivatives through order four at most \(C_j s^{-j}\) and support volume \(O(s^3)\). Its Fourier coefficients are bounded by \(C s^3(1+s|k|)^{-4}\) by integration by parts. Their absolute sum is bounded and periodization preserves the bound. Use \(O(1+\log L)\) dyadic pieces down to below the first nonzero frequency and one smooth outer region. Thus P and Q have the claimed bound.
* The gradient mean is linear interpolation between \(P X\) and \(P Y_u-d_0g\), whose maximum norms are \(O_{\log}(\sqrt b)\). The transverse mean solves the discrete time Dirichlet problem with spatial operator \(d_1^*d_1+d_0d_0^*\) and endpoints \(Q X,QY_u\), since \(d_0^*Q=0\). In the same reflected extension the spatial operator acts by the scalar nearest-neighbor Laplacian on each edge component. The periodic spatial maximum principle with pinned time endpoints gives a maximum bound by the endpoint maximum. This uses the full edge Laplacian only for this transverse problem.

The Gaussian tail and a union bound now permit restriction to \(\max_j\|X_j\|_\infty\le O_{\log}(\sqrt b)\) at conditional cost at most two for every such g. The restrictions lie within the cutoff of §2. Finally require \(|u-1|\le1/\sqrt t\), with Haar mass at least \(c t^{-3/2}\). It follows that a restricted part of the **actual** good-box integral has all links in time gauge within \(O_{\log}(\sqrt{b/t})\) of the identity and is at least
\[
       \sqrt{G(X,X)G(Y,Y)}
                       \exp[-O_{\log}(v/b+1)].                    \tag{7}
\]
Only the angular Haar restriction in this last step costs a logarithm per box. We have not required one specific representative of every omitted site gauge throughout the interior.

## 4. Putting the small boxes together

Drop all faces containing a spatial bond crossing the small boxes. For either diagonal integral this is an upper bound by the product of the free-box diagonal integrals, as each of the omitted factors is at most one. Include all endpoint magnetic half weights in these comparisons. Every bad small box has each diagonal integral at most one.

For the off-diagonal integral keep (7) in each good small box. At the **boundary sites only** of these boxes, restrict each of the interior gauge frames of §2 to be within \(1/\sqrt t\) of one. The cost in the log is \(O(b V\log t/L)\). A site is called a boundary site if any coordinate is at either end of its small interval. At every intermediate time restrict every crossing spatial bond to the same Haar ball, at this same order of cost. The restrictions make each good boundary rung and each spatial edge with both ends on the boundary small after frame restoration. There is no restriction on the frames elsewhere. In particular, an internal edge one lattice step deeper into a box need not be small in the restored coordinates.

A spatial face crossing a small interface has either all its edges crossing or its two internal edges tangential to the interface with both endpoints on it. A crossing electric face only needs the two rungs at the ends of the crossing bond. Thus all these restored face prices, multiplied by t, are \(O_{\log}(b)\) where the boxes are good and within a single large box. This uses (2) for fixed endpoint links crossing the **small** interfaces. There are \(O(bV/L)\) such faces. All faces on large interfaces may instead cost \(2t\) each and number \(O(bV/D)\). Finally give the crude \(2t\) bound to every face incident on a bad box and to its interior faces. Their number is \(O(bVt^{-2})\). The remaining variables in bad boxes can be integrated with unrestricted Haar. No incompatible boundary choice is required.

The geometric means of the free-box diagonal bounds cancel against (7) for good boxes. Combining the costs proves (3), including the factor \(V/b\) in the exponent from translating (5) and comparing transverse endpoints. The argument for (3) is deterministic and also works with any explicit fraction of bad boxes, replacing \(b/t\) by tb times that fraction.

## 5. The actual signed ratio and truncation

The projected joint law of the four endpoints under the two ordinary short rings is proportional to
\[
            \prod_{i=1}^2 T^{m-b}(x_i,y_i) T^b(y_i,x_i).
\]
For the corresponding joined ring replace just the two b-step factors by the crossed ones. If \(P_0,P_1\) are these two normalized probabilities, \(W\,dP_0=H\,dP_1\). Define
\(R_b(x,y)=T^b(x,y)/\sqrt{T^b(x,x)T^b(y,y)}\).
The four diagonal factors cancel exactly, so
\[
           \log W\le -\log R_b(y_1,x_1)-\log R_b(y_2,x_2).
\]
Only the **far** pairs under \(P_1\) need a lower bound. Each individual endpoint under this law is an ordinary joined slice. A union bound on the two applications of (3) shows that \(P_1(W>B)=O_P(t^{-P})\). Therefore
\[
       0\le H-E_{P_0}\min(W,B)
                 = H E_{P_1}(1-B/W)_+\le H P_1(W>B).
\]
This proves (1). In particular no likelihood-ratio moment under an arbitrary pinned law is being used. The construction does not require exact sampling of a conditional interior. The unbounded identity alone would not give the claimed cost.

## 6. Kernel evaluation and a directed lower test

For fixed \(\epsilon>0\) one can compute the four kernels within relative bounds \(e^{\pm\epsilon}\) in \(\exp(O(bm^2\log(t+\log(bV/\epsilon))))\) arithmetic operations at the matched scales. Here is a direct ideal-real-arithmetic implementation. A face of coupling \(s\le t\), including the half-price cases, has weight \(e^{-2s}e^{s(1+\operatorname{Re}U_f)}\). Replace the latter exponential by its positive Taylor sum through degree \(d=O(t+\log(bV/\epsilon))\), with a sufficiently large absolute constant. The nonnegative argument is at most \(2t\), so the relative omitted mass is bounded by a Poisson upper tail, at most \(\epsilon/(C bV)\) by the exponential test at parameter one. The factors depending only on the list of couplings cancel between the two assignments. The products have the required relative accuracy also after integration.

Each integrated raw link appears in at most six plaquettes, so Haar cubature exact through degree \(6d\) suffices independently on each one. For example write \(S^3\) as
\((\sqrt r\cos\theta,\sqrt r\sin\theta,\sqrt{1-r}\cos\phi,\sqrt{1-r}\sin\phi)\)
with uniform independent \(r\in[0,1]\) and angles on their circles. More than \(6d\) equally spaced points on each circle remove every nonzero frequency. Surviving monomials have even total degree in each planar pair and are polynomials in r of degree at most \(3d\), so positive ordinary Gauss quadrature gives \(O((1+d)^3)\) points overall. Keep the endpoints fixed. Sweep the finite tensor network in a spatial direction, retaining the first plane and neighboring planes at the moving boundary for the periodic wrap. Only \(O(bm^2)\) link variables are needed on these planes. This proves the count, with a polynomial overhead for local calculations. It assumes exact arithmetic on the sampled fields and nodes. A finite-precision implementation would need enclosures on its inputs and sums.

If \(\widetilde W\) is computed with those errors, use \(Y=\min(B,e^{-4\epsilon}\widetilde W)\). Then \(0\le Y\le\min(W,B)\) and \(Y\ge e^{-8\epsilon}\min(W,B)\). Thus \(E Y\le H\), even **without** the placement hypothesis. The latter is only needed to know how far below H this particular mean can be. Also \(E Y^2\le B E Y\le B\). For s independent repetitions the sample mean minus \(\sqrt{B/(s\alpha)}\) is a valid lower bound except with probability at most \(\alpha\) by Chebyshev. Independent repetitions must use independent short fields. A joint total variation error of \(\xi\) for the array adds at most \(\xi\) to the failure probability. For fixed sampling tolerance and confidence \(s=O(B)\) suffices. The log arithmetic cost of each evaluation is \(o(Vt^{-1/600})\) since \(m\) grows exponentially in t.

A lower bound \(17/18\) implies \(K_m=-\log H<.061\) and \(S_m<.030\) by PJ §2, with all multiplicities counted. We have no such lower bound on this mean. The matched-volume estimate is still exponentially costly in a power of m, even with the independent starts. The proof has not bounded the cost of obtaining those starts by the same exponent. A continuum result would additionally need the ordered-return and attachment hypotheses.
