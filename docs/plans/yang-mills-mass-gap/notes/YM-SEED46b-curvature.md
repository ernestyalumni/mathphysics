# YM-SEED46b. Curvature in the directional heat tail

## Result

For \(U\ge20\), the upper bound in SEED46 (1) can be replaced by
\[
 \boxed{\frac{(2^{16})^4 m^2 e^{-24U}}{192\lambda\omega\,\beta^4}
                \min\{N,\ 290+207360\,I(X;Z)\}.}                  \tag{1}
\]
All prefix laws, test functions, signs and subtractions are the same as in SEED46. At fixed \(\omega\) and error one may therefore take
\[
             U=\max\{20,\ (\log m)/8-(\log\beta)/6+O(1)\}.
\]
The additional gain comes from centering the full-end score at the flat orbit and paying the tails using simultaneous Wilson face moments. Section 5 identifies the first signed term at fixed cutoff.

## Labels

**Conjectured** pending independent review. **Source-claims** for SEED4, SEED41e and SEED46. An author-side reader checked the translated component argument and the truncation strategy, including the need to average over the original field. We separate the square component for the constants and the signed asymptotic. Paper only.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in SEED4-first-mask SEED41e-odds SEED44-reveals SEED45-separator SEED46-heat-tail
do
    git show bd55bc3dd:"$N/YM-$f.md" | grep -n '^###'
done
~~~

### 1. Translated face costs

Use the unselected pure SU(2) Wilson law and the middle graph of SEED46. Write \(P_f=1-\operatorname{ReTr}U_f/2\), with \(\vartheta_f\) the angle of its holonomy. For any list of at most m distinct translates of a given elementary face,
\[
 \left\|\left(\sum_f P_f^2\right)^{1/2}\right\|_{p}
       \le B_p:=\frac{18\sqrt m+3p}{\beta},\qquad
                    \vartheta_f^2\le5P_f,                          \tag{2}
\]
for integral \(p\ge1\). This uses the actual unconditioned measure. In fact for \(X_f=\beta P_f\), SEED41e (3) gives
\(E\exp(\tfrac12\sum_{f\in A}X_f)\le2^{3|A|/2}\) for each subset A. For \(v\ge0\), except with probability at most \(e^{-v}\), the decreasing rearrangement satisfies simultaneously
\[
                 X_{(k)}\le8\log(\mathrm e m/k)+2v/k .
\]
For a violation use a union bound over the k-subsets. The sum after removing \(e^{-v}\) is bounded by \(\sum_{k\ge1}\exp[-(3-\tfrac32\log2)k]<1\). By \(\sum_{k\le m}\log^2(\mathrm e m/k)\le5m\) from the decreasing integral and \(\sum_{k\ge1}k^{-2}\le2\), the Euclidean norm is then at most \(18\sqrt m+3v\). Integrating this tail gives (2).

For a random array \(D_e\) indexed by the positive middle links use
\[
 \mathcal N_p(D)=\max_{\text{direction }i}
       \left\|\left(\sum_{e\parallel i}|D_e|^2\right)^{1/2}\right\|_p .
\]
In a sum over translated patterns at e with fixed direction, any specified face in the pattern runs through distinct parallel translates as e varies. Any specified positive edge in it runs through distinct links in its own direction. Restrictions to placements where a pattern exists only decrease these upper norms. We use these facts with the triangle inequality before summing over patterns. They avoid a maximum over the costs of all the faces.

### 2. Orbit derivatives and the component of length four

Use \(u\ge20,\ a=8e^{-3u/2},\ q=128a\). For input links x on the middle graph, average their site gauges and then heat the links independently at time u. Let \(P_x(z)\) denote the resulting density and \(P_*(z)\) its counterpart starting from all identity links. These P symbols with input subscripts denote orbit densities, distinct from the face costs in (2).

Use \(J_{H,e}(x)\) of SEED4 (7) for arbitrary earlier **middle** links \(H\) and new link \(e\notin H\). These auxiliary sets are unrelated to the endpoint histories. Recall the exact expansion
\[
 J_{H,e}(x)-1=\sum_{C\ni e} w_C(x)R_C(x),\qquad
 R_C=Z_{H\setminus I_H(C)}/Z_H .
\]
Here \(Z_H\) integrates the product of heat factors on H over independent vertex gauges, and \(J_{H,e}=Z_{H+e}/Z_H\). Each C is a vertex-connected set of edges in \(H+e\). Its weight integrates the product of the heat factors minus one on each edge of C. The deletion list \(I_H(C)\) contains all H edges incident to a vertex of C, including those in C. The ratio \(R_C\) does not depend on the observed \(z_e\). Thus the derivative in \(z_e\) acts on \(w_C\) alone. We have \(J_{H,e}\ge1-a,\ \|\nabla_{z_e}J_{H,e}\|\le a\), by integration against the normalized earlier density.

A leaf kills \(w_C\) and its derivative. For a surviving component of d edges there are at most d vertices, hence at most \(8d\) deleted links. The lifted graph is simple, bipartite and nonwinding. The only possibility with \(d<6\) is a square. Indeed a cycle must have even length at least four, and adding a single distinct edge to a square would create a leaf or require a diagonal. For each e there are at most six squares through it.

For a square f let \(x_f,z_f\) be the oriented products. Then
\[
             w_f(x)=\sum_{l\ge1}e^{-2l(l+2)u}\chi_l(x_f)\chi_l(z_f).
                                                                    \tag{3}
\]
Here \(\chi_l\) has dimension \(l+1\). To see this, first use the four full heat kernels. Integrate the three internal gauges along the cycle by central convolution, reversing any edges as needed by inversion symmetry. At the remaining root one averages the time-\(4u\) kernel on \(z_f^{-1}g x_f g^{-1}\). Conjugation integration cancels the dimension in the character expansion. The constant is removed because all proper nonempty subsets of the square have a leaf.

For \(\chi_l\) the absolute and unit derivative bounds are \(l+1\) and \(l(l+1)\). Also
\(|\chi_l(x_f)-\chi_l(1)|\le(l+1)l^2P_f\), by summing the weights and using \(1-\cos(k\vartheta)\le k^2(1-\cos\vartheta)\). Thus both the difference from the flat weight and the norm of the corresponding \(z_e\)-derivative difference are at most \(5e^{-6u}P_f\). The first term costs four and the remaining series is bounded by one in these units, by the consecutive ratio at most \(18e^{-10u}\).

### 3. All other components and the normalization

For a fixed d-edge pattern with \(d\ge6\), the two differences just considered are bounded by
\[
             \frac{a^d d^3}{2}\sum_{j\le d^3}\vartheta_{f_j}^2 .    \tag{4}
\]
The faces in this list can repeat and need only lie in the ambient lattice. As in SEED4 (8), gauge a spanning tree of C to identity and move each remaining chord from identity on a geodesic. Each chord angle is bounded by at most \(d^2\) face angles by sorting the lifted loop steps. Fix the tree and sorting order by the pattern so the lists translate with e. The sum of the chord speeds is bounded by at most \(d^3\) such angles. At the starting point the first derivative in the input vanishes by common conjugation, also after the observed derivative. The second derivative is bounded by \(a^d\) times the square of the sum of speeds. Indeed a heat factor minus one with up to two input derivatives and one observed derivative is bounded by a after factoring out the speeds. In the representation of degree l each generator costs at most l, so the majorant is \(\sum_{l\ge1}(l+1)^2l^3 e^{-l(l+2)u/2}\le a\), by ratio at most \(18e^{-5u/2}\). Taylor's formula and Cauchy–Schwarz give (4).

Let \(D_e,D'_e\) be the suprema over all H excluding e and all z of the absolute difference from flat of \(J_{H,e}\), respectively the norm of the difference of its \(z_e\) gradients. In the following estimates x is the ordinary Wilson Z. Write \(M=\max(\mathcal N_p(D),\mathcal N_p(D'))\). Each deletion ratio satisfies
\[
 R_C\le(1-a)^{-8d}\le2^d,\qquad
 |R_C(x)-R_C(*)|\le 2\cdot2^d\sum_{f\in I_H(C)}D_f .
\]
Restore the deleted links in any fixed order and telescope the product of reciprocal next densities. For a square use the sharper \(R_C\le(1-a)^{-32}\le2\). For fixed direction of e, each component can be encoded by one of at most \(64^d\) direction words of a doubled Euler walk from the tail of e. Allowing all words overcounts and is harmless. For the ratio differences take the sum over all incident middle-link offsets of that component, regardless of H. At most \(8d\) offsets occur and each has norm bounded by M as in §1. Thus taking suprema separately at every e is allowed.

The square contribution from the weight differences costs \(6\cdot2\cdot5 e^{-6u}B_p\) by (2) and (3). For larger components each term of the list in (4) costs at most \(5B_p\) in the translated norm. For every ratio difference the flat weight or its derivative costs at most \(a^d\). Consequently
\[
 \begin{split}
 M&\le60e^{-6u}B_p+\tfrac52 B_p\sum_{d\ge6}d^6 q^d
                             +16M\sum_{d\ge4}dq^d\\
  &\le64e^{-6u}B_p.                                                \tag{5}
 \end{split}
\]
For the absorption, \(q=1024e^{-3u/2}<1/128\). The middle series with its factor is bounded by \(5\cdot6^6 q^6\le e^{-6u}\) at \(u\ge20\). The last coefficient is at most \(80q^4<1/64\).

Use H equal to all other middle links for each e. The log derivative of the full density in that coordinate is then the log derivative of \(J_{H,e}\). The difference bound uses \(D'_e/(1-a)+aD_e/(1-a)^2\). Combining four orientations and \((1-a)^{-2}\le2\) gives
\[
 \left\|\sup_z\left|
       \nabla\log P_Z(z)-\nabla\log P_*(z)\right|\right\|_{L^p(Z)}
                     \le256 e^{-6u} B_p .                           \tag{6}
\]
All inner norms on the gradient are Euclidean in the product tangent space. No face estimate was conditioned on an atypical endpoint.

### 4. Truncation on the actual field

Use the common subtraction \(v(z)=\nabla\log P_*(z)\) in SEED46 (6). The density of \(T_u\) given the full ends is the mixture of \(P_Z\) under \(Z\mid X,Y\) by gauge invariance. Its log gradient uses the **posterior** weights after seeing \(T_u\). Conditional Jensen and then averaging over \(X,Y,T_u\) show that the \(L^p\) norm of \(V_*\) in SEED46 is bounded by (6). Explicitly one may draw Z given X,Y, randomize its gauges independently, and draw \(T_u\) from the orbit density. This has the correct law of \((X,Y,T_u)\). In estimating the gradient of the mixture one uses this auxiliary posterior on the input of the orbit density.

Take the integer \(p=4+\lceil\log N\rceil\). By \(m\ge32s^3,\ s\ge8,\ N\le27m^2\) it satisfies \(p\le\sqrt m\). Define
\[
 D_*=4\cdot256\cdot21\,e^{-6u}\sqrt m/\beta .
\]
Then \(\|V_*\|_p\le D_*/4\). Split \(V_*=V_g+V_b\) by retaining \(V_g=V_*1_{\{|V_*|\le D_*\}}\). In particular \(E|V_b|^i\le D_*^i4^{-p}\) for \(i=2,4\).

For a vector W replacing \(V_*\) write \(A(W),B(W)\) for the two conditional squared increments averaged separately at \(H,K,T_u\), as on the right of SEED46 (6). Each is bounded by \(E[|W|^2\mid H,K,T_u]\). The true product \(A(V_*)B(V_*)\) is bounded by four times
\[
           A(V_g)B(V_g)+2D_*^2 E[|V_b|^2\mid H,K,T_u]
                                      +E[|V_b|^4\mid H,K,T_u] .
\]
Apply SEED46 (8) to the good vector. In the last two terms the average restores the full original law for every position pair. Let \(M_0=\min\{N,290+207360 I(X;Z)\}\). Since \(N4^{-p}\le1\),
\[
 \Gamma(u)\le4D_*^4(M_0+3)\le16D_*^4 M_0
                 \le (2^{16})^4 e^{-24u}m^2 M_0/\beta^4 .          \tag{7}
\]
The normalization \(M_0\ge1\) uses the nonempty lists here. The truncation is used only in this inequality, preserving the actual signed gradient in SEED46 (3). Integrating with the exponential allocation in that note proves (1).

### 5. Which signed mode comes first

At **fixed regulator** write \(t_f(x)=\operatorname{ReTr} x_f/2\) for each unoriented elementary square all of whose links belong to the middle graph. At the true endpoint prefixes put
\[
 \begin{split}
 A_f(w)&=E[t_f(Z)\mid H,K,W=w]-E[t_f(Z)\mid H,K],\\
 B_f(v)&=E[t_f(Z)\mid H,K,V=v]-E[t_f(Z)\mid H,K].
 \end{split}
\]
Use the SEED46 functions \(L,Z_2\) and local law \(\mathsf Q=P_{W|H,K}\otimes P_{V|H,K}\). Then for any \(0\le\theta\le1\)
\[
 S_\theta(u)=48e^{-12u}\,
          \Sigma\sum_f\mathsf Q\!\left[A_f B_f (L-\theta\lambda Z_2)\right]
                          +O_m(N e^{-15u}).                        \tag{8}
\]
The remainder in this display is not used in (1).

Indeed the finite orbit density has expansion
\[
 P_x(z)=1+4e^{-6u}\sum_f t_f(x)t_f(z)+O_m(e^{-9u})
\]
also in the first observed derivatives. Expand directly over all subsets in the finite graph. Removing leaves, the square in (3) is the only surviving subset of size at most five, with its leading term from degree one. All larger subsets cost \(O_m(a^6)\). Mixtures conditional on any of the indicated endpoint pins preserve these uniform errors. Thus in SEED46 (2) the log gradient of a is
\(4e^{-6u}\sum_f A_f(w)\nabla t_f(z)+O_m(e^{-9u})\), by the ratio of the two heat densities with and without W. Similarly use \(B_f\) for b. Their joint weight \(p(z)a(w,z)b(v,z)\) relative to \(\mathsf Q(dw\,dv)\,dz\) is \(1+O_m(e^{-6u})\). Finally each \(t_f\) has Laplacian eigenvalue \(-12\), squared Haar norm \(1/4\), and is orthogonal to each other \(t_{f'}\) by integrating a link unique to one of the faces. Thus \(\int\nabla t_f\cdot\nabla t_{f'}=3\,1_{\{f=f'\}}\), yielding the positive coefficient 48. The tested pairing itself can have either sign in the algebra. Averaging the two face responses separately would remove it.

## Not done / not checked

**GAP:** The bound (1) is for the last part of the integral, beginning no earlier than heat time 20. It leaves the finite signed range in SEED46 (4) open. The \(\beta^{-4}\) gain need not offset the boundary growth at physical separation. The leading expansion (8) has no uniform remainder in m asserted. The family and order are unchanged, \(s=\lceil L_{\rm phys}/a_{\rm mesh}\rceil\), cutoff first at fixed issued outer index and then the same outer returns. No mass gap follows.

## Resume here

At shorter heat time a uniform orbit expansion becomes expensive. Compare the first signed modes in (8) to the full response by a time-local estimate on the derivative of the test, retaining the joint prefix distribution. Any extension toward the low-time portion must price the modes omitted at those times.
