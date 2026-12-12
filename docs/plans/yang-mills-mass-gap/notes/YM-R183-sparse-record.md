# YM-R183 | Exact reconstruction from a sparse random record

## Result

Use the ordinary four-dimensional periodic fundamental \(SU(2)\) Wilson law at \(t/\log M\to a>0\). On time period \(m=LM\) even and spatial periods \(2m\), let \(V=(2m)^3\). Near one spatial slice we construct a randomized record of spatial walls through a short time interval, quantized low modes of its outer caps, one flag per spatial cell, and the actual central links of the exceptional cells. The record uses \(o(V)\) expected continuous link labels and \(o(V)\) discrete bits. It requires no shared continuous random seed.

The full central crossing can be reconstructed by a probability kernel on this record, independently of everything outside the collar **given the record**. For opposite collars, the two records therefore give an exact upper test on the physical transfer cost. A small record cost, or small mutual information of the records, is equivalent to the physical six-percent test when the fixed length multiplier can be enlarged. The construction gives no such small absolute information bound.

## Labels

**conjectured**. Paper argument developed with a parallel Codex investigation. We use the Dirichlet comparison of YM-R179, with the shorter-height extension below, the joint Wilson price moment and transfer argument of YM-R177, and the spatial and growth bounds of YM-R165 and YM-R134L. No measurement. The construction is a probabilistic representation. Evaluating its conditional densities could be expensive.

## Evidence

### 1. What is recorded

Links have probability Haar reference measure and each elementary face has price \(c_p=1-\operatorname{Re}U_p\) in unit quaternions. Use large \(t\), and put
\[
   \ell=\lfloor t^{1/40}/2\rfloor,\qquad R=2\ell,\qquad
                 h=\left\lceil R^{1/4}(\log t)^{3/4}\right\rceil .    \tag{1}
\]
In particular \(2\le h\le R\le t^{1/40}\) eventually. More generally the bounds below apply to \(2\le h\le R\) with the indicated dependence on \(h\).

For each spatial circle of length \(N_i\ge2\ell\), use \(\lfloor N_i/\ell\rfloor\) intervals, distributing the remaining steps among them. The three side lengths \(l_j\) of each cell lie in \([\ell,R]\). A vertex is on the walls if at least one of its coordinates lies on an interval endpoint. The other vertices are interiors of single cells. As in YM-R177, retain the spatial edges with both endpoints on the walls and the temporal links at wall vertices. For the crossing \(0\to1\) retain this wall history \(W\) on \([-h,h+1]\), with \(2h+2\) spatial layers and \(2h+1\) temporal steps. Use a time period with room for the collar. The same construction translates to other crossings.

In one column write \(e=(e_-,e_+)\) for the unretained spatial links on the two outer caps at \(-h,h+1\). Write \(z=(x,g,y)\) for the unretained central spatial links at \(0,1\) and the interior temporal links from \(0\) to \(1\). Thus \(g\) is part of the physical central field. The retained wall data supply the other links at this crossing. We take all spatial periods at least twice the minimum cell length and eventually the minimum length at least two. Thus no cell wraps an entire spatial circle. Each face with a free variable inside the collar belongs to a unique column. Given \(W\) and all cap fields, the interiors are independent bridges depending on the corresponding cap and wall data, and are independent of the exterior. No assertion of independence of the caps is made.

The additional record in each column consists of two discrete cap tags, a success flag, and, only on failure, \(z\) itself. The tags are defined in section 2. The flag uses the genuine conditional bridge density of section 4. In particular this construction needs access to the path, including its caps, before forming the record. It does not modify the Wilson law.

### 2. Cap labels and the short cylinder estimate

Use the two half-cylinders of height \(h\) from the outer caps to their neighboring central spatial layers. Orient either one from its cap to the center, inverting temporal links if necessary. Write \(H(a,b)\) for the integral with fixed lateral wall, outer spatial end \(a\) and central spatial end \(b\), including all prices on that cylinder as in YM-R179 (1). In this section \(a,b\) specify only nonwall links. Define
\[
                    N=R^3(h+1),\qquad s=N\log t/t .
\]
Call a pair \((a,b)\) cheap if there is a configuration on that cylinder with the specified ends and total price at most \(s\).

Fix a deterministic tree on the cubical surface at the cap time of that half and a root frame equal to identity. Transport boundary frames along the temporal lines of the wall so its temporal links become identity. Then at each end fix the interior first-direction trees from the plane \(x=0\). These frame choices are continuous functions of the links, and the two ends use only the common wall and their individual data. Different columns may use different frames on the same wall since these choices are local changes of variables in separate integrals. For defining labels everywhere, use a bounded continuous function of a quaternion equal to its principal imaginary logarithm when \(\operatorname{Re}u\ge1/2\) and zero when \(\operatorname{Re}u\le0\). Such a function is obtained by multiplying the logarithm by a continuous cutoff before reaching the singular point. On all cheap ends it agrees with the actual logarithm for sufficiently large \(t\), by the bounds below.

Let \(G\) be the spatial gradient from strictly interior vertices with zero boundary, and \(C\) spatial curl on the edges touching the interior, extended by zero on the wall. Both are real matrices with a copy for each of the three logarithm coordinates. Put
\[
                   P=I-G(G^*G)^{-1}G^* .
\]
For each spatial shape fix an orthonormal eigenbasis of \(C^*C\) on \(\ker G^*\). Take the cap's tree-coordinate vector of cutoff logarithms, including zeros on its fixed tree links, and project by \(P\). The tag records its scalar coefficients for
\[
                   \sqrt\lambda\le A\,\frac{\log t}{h},            \tag{2}
\]
quantized in intervals of length \(t^{-4}\), with \(A\) a sufficiently large absolute constant. Use a fixed tie rule at shared interval endpoints. Only the caps are tagged.

For the dimension count, the relative Laplacian \(GG^*+C^*C\) in the first spatial component is the sum of \(d_1d_1^*,d_2^*d_2,d_3^*d_3\) on the three tensor factors. Here \(d_j\) takes differences of \(l_j-1\) interior vertex values, zero at the two ends, onto \(l_j\) edge positions. The mixed terms cancel by commutation on distinct factors. The other components use the corresponding permutations. As in YM-R179 (9)–(10), the eigenvalues are the sums of \(4\sin^2(k_j\pi/(2l_j))\) with indices \(1\le k_j<l_j\) in the two transverse directions and \(0\le k_j<l_j\) in the component's own direction. The zero index comes from the one-dimensional nullspace of \(d_j^*\). Restriction to \(\ker G^*\) can only decrease these multiplicities. In particular \(8/R^2\le\lambda\le12\), and (2) selects at most
\[
                   C_1(1+R\log t/h)^3                             \tag{3}
\]
real dimensions including colors. This follows from the lower bound \(4k_j^2/l_j^2\) on each summand. All scalar coefficients have magnitude at most \(C_2 R^{3/2}\) by the bounded cutoff and orthogonal projection. Thus each value uses \(O(\log t)\) bits, even away from the cheap set.

We give the comparison needed for these shorter cylinders. The spectral split below replaces the long-height bound of YM-R179 (13). All asymptotic estimates are uniform over these walls and ends once the constants \(A,J\) have been fixed. Hold the wall fixed and choose a fixed closed tag cell, using the closures of the quantization intervals. Suppose
\((a_1,b_1)\) and \((a_2,b_2)\) are cheap and both caps lie in this cell. In the common frames all wall links are within \(C\sqrt{(R^2+h)s}\) of identity. Indeed, each time-zero surface chord closes with its tree path on the cubical sphere and can be filled by at most \(6R^2\) faces. Propagate by the \(h\) temporal wall faces over that edge. The sum of the face distances across any such filling bounds the loop distance, by cancellation and bi-invariance. Cauchy–Schwarz gives the claimed estimate. The interior tree detours of YM-R179 then give
\[
                   u_*=C_J R\sqrt{(R^2+h)s}                        \tag{4}
\]
as a bound on all link distances for any of the four pairings on the set of price at most \(Js\), with fixed \(J\). The transverse detours have strip area at most \(R\). The last first-direction edge on each row uses a rectangle to the exterior with at most \(R^2\) faces and at most \(3R\) exterior edges. An interior temporal link uses the first-direction strip between its two rooted paths. These bounds also hold for the additive logarithms on the set \(Q\le Js\), where \(Q\) is half the sum of squared signed face sums with the fixed logs included. Use additive telescoping and the known small wall logs in this case. In particular no logarithm near its cut is used on a cheap end.

Let \(M_{ij}=\min Q\) with data \(a_i,b_j\), minimizing over all free Euclidean tree coordinates. We recall why the endpoint interaction is small. In \(Q\), minimization over the interior temporal variables replaces each temporal squared difference by its projection \(P\), with the specified wall shift included. Spatial tree-zero variations project bijectively onto \(\ker G^*\) since subtracting a unique gradient fixes the rooted trees. The curl is unchanged. Thus the reduced Hessian is the time Dirichlet difference Laplacian on layers \(1,\ldots,h-1\) plus \(C^*C\) on \(\ker G^*\). In an eigenmode \(\lambda\), the inverse entry between its first and last time layers is
\[
       b_h(\lambda)=\frac{\sinh\omega}{\sinh(h\omega)},\qquad
                         \cosh\omega=1+\lambda/2.                 \tag{5}
\]
Indeed the solution of the tridiagonal system with unit source at the last layer is \(\sinh(j\omega)/\sinh(h\omega)\) at layer \(j\), by the second-order recurrence including its two boundary equations. For \(0<\lambda\le12\), \(0<b_h\le1\) and \(b_h\le C e^{-c h\sqrt\lambda}\) whenever \(h\sqrt\lambda\ge1\), since \(\omega/\sqrt\lambda\) has a positive continuous extension at zero.

The only dependence of the reduced linear term on the ends comes from their projected values at the first and last free layers. Completing the square, the mixed difference
\[
              M_{11}+M_{22}-M_{12}-M_{21}
\]
is, up to sign, the pairing of their two projected end differences through (5). The fixed wall shifts and diagonal terms cancel. On the low modes the cap difference has norm \(O(R^{3/2} t^{-4})\) by the common closed tag. Every projected end has norm \(O(R^{3/2})\). On the other modes (5) has norm at most \(C e^{-cA\log t}\). Thus for \(A\) large,
\[
              t|M_{11}+M_{22}-M_{12}-M_{21}|
                   \le C t R^3(t^{-4}+e^{-c A\log t})=O(t^{-1}).   \tag{6}
\]
This estimate needs just the small end logs, the common wall and the cap tags. The two central ends need not have similar labels.

### 3. Extending to the entire product of admissible data

For a fixed wall and closed tag cell, let \(\mathcal E\) and \(\mathcal B\) be the respective projections of the cheap-pair relation restricted to that cell. In particular \(\mathcal E\) contains only caps in the cell. Each \(a\in\mathcal E\) has a cheap partner \(b_a\), and each \(b\in\mathcal B\) has a cheap partner \(a_b\) with the same closed tag. We will use the whole product \(\mathcal E\times\mathcal B\). A pair in this product need not be cheap.

The bounds in YM-R179 (7)–(8) remain valid for the heights in (1). On either of the sets of price or quadratic action at most \(Js\), each original face price differs from its quadratic term by \(O(u_*^3)\) by the first-order quaternion product expansion and the squared chord formula. The Haar Jacobian in principal logarithms per free link is \((2\pi^2)^{-1}(\sin |z|/|z|)^2\). Thus the total error in the exponent including the logarithmic density, apart from the constant Haar factor, is at most \(C(tNu_*^3+Nu_*^2)=O(t^{-1/20})\). Indeed \(N=O(R^4)\), \(u_*=O_J(R^4\sqrt{\log t/t})\), and \(R\le t^{1/40}\).

A cheap pair has \(M\le s+O(t^{-1-1/20})\) on evaluating its given path. Apply (6) to \((a,b_a),(a_b,b)\). Nonnegativity of the other exchanged minimum proves \(M(a,b)\le3s\) for every pair in \(\mathcal E\times\mathcal B\). The same small coordinates and fixed wall apply throughout this product. We obtain
\[
         H(a,b)=c_0^{d/3}(2\pi/t)^{d/2}(\det B)^{-1/2}
                      e^{-t M(a,b)}(1+O(t^{-1/20})),                 \tag{7}
\]
where \(c_0=(2\pi^2)^{-1}\), \(B\) is the full quadratic Hessian on the free tree variables and \(d=O(N)\) their real dimension. This Hessian is common to the four pairings. It is positive definite by the projected minimization and positivity of \(G^*G\) on the temporal variables. Its upper bound \(24I\) follows from four edges per face and at most six faces per edge.

For completeness the Gaussian in (7) has integral at least \(\exp(-3ts-C N\log t)\). Choose \(J\) a sufficiently large fixed constant. The compact tail beyond action \(Js\) is at most \(e^{-Jts}\). The Gaussian fraction beyond \(Q=Js\) is \(O(e^{-c N\log t})\) by the chi-squared moment at \(1/4\) for \(2t(Q-M)\). The constants in both tails can be made sufficient for the error in (7). For the upper comparison integrate on the compact low-action set and extend the Gaussian to the full Euclidean space. For the lower comparison integrate over \(Q\le Js\), which lies inside the injective chart by (4). This proves (7) without needing a compact low-action path specified in advance for an exchanged pair.

Now apply (6) directly to arbitrary \(a,a'\in\mathcal E,\ b,b'\in\mathcal B\). All of their logs are small by their individual witnesses. By (7) the determinant and the constant Haar factors cancel, giving
\[
   \left|\log\frac{H(a,b)H(a',b')}{H(a,b')H(a',b)}\right|
                                       \le C t^{-1/20}.             \tag{8}
\]
The uniform extension to this full product is important for the probability construction.

### 4. Splitting the physical channel

Return to a full column in the collar. For fixed walls and the two tags apply section 3 separately on each half. Write
\[
       E_*=\mathcal E_-\times\mathcal E_+,\qquad
       B_*=\mathcal B_-\times SU(2)^v\times\mathcal B_+ ,
       \qquad v=\prod_{i=1}^3(l_i-1).
\]
The group factor allows all interior temporal links across the central step. Conditional on walls and the two raw caps \(e\), the central density relative to product Haar \(dz\) is
\[
        p_e(z)=\frac{H_-(e_-,x)\,L_W(x,g,y)\,H_+(e_+,y)}
                              {Z_e(W)} .                          \tag{9}
\]
Here \(Z_e(W)\) normalizes the density. The two halves include every spatial price on their respective ends, in particular the spatial prices at times zero and one once each. The central kinetic factor \(L_W\) is the product of the actual crossing plaquette weights, with the exterior temporal links given by the walls. Any factors depending only on the walls cancel in normalization. In particular \(g\) has not been replaced by independent Haar under the conditional probability law. Formula (9) uses raw coordinates. The gauge changes in sections 2–3 only evaluated the two integrals.

For \(e,e'\in E_*\), \(z,z'\in B_*\), applying (8) on the two sides gives
\[
                 p_e(z)p_{e'}(z')
               \le e^\eta p_e(z')p_{e'}(z),\qquad
                        \eta=C_* t^{-1/20},                       \tag{10}
\]
for a sufficiently large fixed constant \(C_*\). Both the central factors and the normalizers cancel. All densities are strictly positive, continuous functions of the data on the full finite compact coordinate spaces.

Here is the common part, with dependence on walls and tags understood. Put
\[
       b(z)=\mathbf1_{B_*}(z)\max_{e'\in E_*}p_{e'}(z),
           \qquad p_*(z)= b(z)\Big/\int b(z')\,dz' .
\]
Take the maximum over an empty set to be zero. If the denominator vanishes, there is no common part and we always fail. Otherwise, for fixed \(e\in E_*\) and \(z,z'\in B_*\), equation (10) gives
\[
 p_e(z')p_{e'}(z)\le e^\eta p_e(z)p_{e'}(z')
                 \le e^\eta p_e(z)b(z')
\]
for every \(e'\in E_*\). Take the maximum on the left without changing this last upper bound. Integrating in \(z'\), and then using the same argument with \(z,z'\) exchanged, yields
\[
 e^{-\eta}p_e(B_*) b(z)\le p_e(z)\int b
                         \le e^\eta p_e(B_*) b(z).
\]
Both comparisons hold even if \(\int b<1\). In particular, on the whole central space,
\[
       p_e(z)\ \ge\ a_e p_*(z),\qquad
          a_e=\mathbf1_{E_*}(e)e^{-\eta}p_e(B_*).                  \tag{11}
\]
In the zero-denominator case \(a_e=0\) as well, since either \(E_*\) is empty or \(B_*\) has Haar measure zero.

All of these prescriptions are measurable. The chosen tree transformations and cutoff logarithms are continuous. The finite quantization with a tie rule is Borel. For fixed tag values, requiring the coefficients to be in their closed intervals and the action to be at most \(s\) gives a compact graph in the wall, end and path data. The admissibility relations have compact graphs by projection, including their dependence on the walls. Maximizing a nonnegative continuous function over these compact sections gives an upper semicontinuous value with zero on empty sections, by extracting a convergent subsequence at a positive limit superior. Multiplying by the indicated closed-set indicator preserves measurability. Integration and normalization in the positive-denominator case give a probability kernel. On unused zero-denominator sections one may choose any fixed probability kernel. The individual cheap witnesses used in section 3 need no measurable selection.

With the original path still distributed by the Wilson law, draw a success flag with probability \(a_e p_*(z)/p_e(z)\) conditional on the raw caps, central variables and walls. Use independent auxiliary randomness in the different columns. By (11) this is a probability. Conditional on caps and walls, the success probability is \(a_e\), and on success the central law is exactly \(p_*\). On failure it is
\[
                         \frac{p_e-a_e p_*}{1-a_e}.                \tag{12}
\]
A failure records \(z\). The record \(\mathcal R\) consists of \(W\), the actual cap tags, the flags and these exceptional central variables.

Given all the outer caps and the walls, the column laws and auxiliary coins are independent. After conditioning also on the recorded flags and failures, the successful columns have the product of their \(p_*\) laws. Those laws depend only on the record, and the failed central variables are already specified. Thus conditioning down from the full caps leaves the same product, even if the caps are correlated given the record. The full central crossing is independent of the exterior given \(\mathcal R\). Shared wall links are deterministic on this conditional space. One may reconstruct the crossing by retaining the failed columns and wall links and sampling the successful ones independently.

### 5. Size and information charges

For the full set of faces of any fixed half-cylinder, including its wall, let \(S\) be the sum of their prices on the original path. The joint moment of YM-R177 (1) gives \(\mathbb E\exp(tS/2)\le\exp(CN)\), hence
\[
                   \Pr(S>s)\le e^{C N-ts/2}
                                      \le e^{-c N\log t}
\]
for large \(t\). The bound is under the true unconditioned periodic law. It follows by softening all four-cells incident to the selected faces and applying the Wilson total price moment, with at most \(C N\) selected faces. The restrictions of the actual path to the two cylinders are themselves the required witnesses on the event that each such sum is at most \(s\). On that event, the actual caps lie in \(E_*\) and the actual center in \(B_*\), because the tag closures include the actual quantized values. Averaging (11), the failure probability in any column is therefore at most
\[
             1-e^{-\eta}(1-2e^{-c N\log t})
                         \le p_0=C t^{-1/20}.                      \tag{13}
\]
This is an averaged estimate. There can be walls and caps where the flag always fails.

For one cell put \(n=\prod_j l_j\), \(k=\sum_i l_i\prod_{j\ne i}(l_j-1)\). There are \(k\) spatial edges touching its interior, \(v\) interior sites, and \(2k+v\) possible exceptional central links. The exact wall count is the sum over cells of
\[
                    (2h+2)(3n-k)+(2h+1)(n-v).
\]
Indeed the half-open cells count all vertices once and the unretained links belong to unique interiors. For \(V=\prod_i N_i\) there are \(O(V/R^3)\) cells. From (3), (13) and these counts,
\[
 \begin{aligned}
 \mathbb E[\text{recorded continuous links}]
       &\le C V(h/R+p_0),\\
 \text{recorded bits}
       &\le C V\left(\frac{(\log t)^4}{h^3}+\frac1{R^3}\right).    \tag{14}
 \end{aligned}
\]
The bit count uses \(h\le R\) and includes the flags with a fixed ordering of the cells, which also identifies every exceptional link position. The expected number of private fair bits needed for the flags is at most two per cell because successive bits of a uniform number leave the comparison with a given probability undecided with probability at most \(2^{-j}\) after \(j\) bits. This ideal probability construction assumes access to the exact comparison probabilities. The uniform numbers are not retained. A reconstruction kernel can use its own independent randomness, for example a private uniform variate per successful cell by standard Borel sampling. No real seed is transmitted.

With (1) both counts in (14) are \(o(V)\). The deterministic wall count is \(O(V R^{-3/4}(\log t)^{3/4})\). The exceptional continuous count is \(O(V t^{-1/20})\) in expectation. On individual paths the continuous count can still be of order \(V\). Continuous labels in (14) are actual links and have no asserted finite bit precision.

For an observation \(U\) outside the open collar, with no access to its private coins, the record also has a direct Shannon estimate. Take \(U\) on exterior links disjoint from the walls or a randomized observation there with independent randomness. In particular the other record on a disjoint collar is allowed. For the Wilson law each link conditional on all others is a quaternion tilt of radius at most \(6t\). Its density is bounded by \(C(1+t)^{3/2}\). To see this, use a Haar ball of radius \((1+6t)^{-1/2}\) at a maximizer, on which the exponential drops by at most a constant factor. The bound persists under conditioning on a subset of the other links and successive disintegration. Thus the information \(I(U;W)\) is bounded by \(C\log(2+t)\) per wall link, by comparison with product Haar. The cap tags and flags contribute at most their bit counts times \(\log 2\).

To bound the information of the exceptional data after the discrete record is known, condition also on the full outer caps. Given the walls and caps, the original \(p_e\) is bounded above by \([C(1+t)^{3/2}]^{2k+v}\) by the same successive one-link estimate. This concerns the **raw** central variables including \(g\). Given the flags and the full caps, the failed central variables have independent densities (12), each bounded by the preceding bound divided by \(1-a_e\). The successful variables are integrated out. Comparing the conditional law to product Haar on the indicated failure positions bounds the additional mutual information with \(U\), since the exterior is screened by the caps and walls, and mixing over the unobserved caps preserves the divergence upper bound by convexity. In detail, if \(D\) contains the walls, tags and flags, \(F\) the transmitted failures, \(A\) the full caps and \(Q_D\) this reference Haar law, we use
\[
 I(U;F\mid D)\le I(A,U;F\mid D)=I(A;F\mid D)
 \le\mathbb E\,D_{\rm KL}(P_{F\mid A,D}\Vert Q_D).
\]
This comparison does not charge the information in the additional conditioning caps to the record. One column contributes at most
\[
       C p_0(2k+v)\log(2+t)+
                         \mathbb E[-(1-a_e)\log(1-a_e)] .
\]
The last term is at most the binary entropy \(h_2(p_0)\) in nats for \(p_0\le1/2\), by concavity and (13). In particular the exceptional part has a small **per-site** charge, without a uniform conditional likelihood bound on each rare event. Altogether
\[
 \begin{aligned}
 I(U;\mathcal R)
   &\le C V\left(\frac{h\log(2+t)}R+
              \frac{(\log t)^4}{h^3}+p_0\log(2+t)+\frac1{R^3}\right)\\
   &\le C' V R^{-3/4}(\log t)^{7/4} .                             \tag{15}
 \end{aligned}
\]
This rate is weaker than the existing physical density comparison of YM-R165 and YM-R167 if their paper inputs hold. The gain here is an exact representation from a smaller expected set of link variables. In particular (15) cannot justify throwing away the failed columns on the scale of a bounded **total** information.

### 6. Forward and reverse physical tests

Let \(X,Y\) be the full spatial slices at times \(0,m/2\), with \(m=LM\) even. Use disjoint collars as above at these two times and independent private coins. Given the full outer cap slices the two collars are conditionally independent. The product reconstruction of section 4 remains valid given the other collar and those outer slices. Consequently the joint law of \(X,Y\) is exactly obtained by applying separate probability kernels to the joint record law of \(\mathcal R_X,\mathcal R_Y\).

For a two-side law \(p\), define \(k(p)\) as minus the logarithm of the affinity between two independent copies and their swap of second sides, as in YM-R135. This definition includes discrete flags and conditionally present continuous fields. Equivalently one can use a disjoint union over the flags with the indicated Haar reference on each branch. Under separate local probability kernels the affinity increases by Cauchy–Schwarz on fibers, since applying the same two kernels to each copy commutes with the swap. Thus the cost decreases. Also \(k(p)\le2I(p)\) as in YM-R177 section 4. Indeed, for the Hilbert–Schmidt operator with kernel \(\sqrt p\), the sum of the fourth powers of its singular values is the swap affinity. The largest singular value is at least the overlap against the square roots of the two marginals, and Jensen under the joint law bounds this overlap below by \(e^{-I/2}\).

Write \(T\) for the physical Wilson transfer of YM-R172, \(Z_j=\operatorname{Tr}T^j\), \(S_j=Z_j/\|T\|^j\) at the same coupling and spatial periods \(2m\). The joint density of \(X,Y\) is \(T^{m/2}(x,y)^2/Z_m\) and its cost is \(K_m=2\log Z_m-\log Z_{2m}\). Therefore
\[
              K_m\le k(\mathcal R_X,\mathcal R_Y)
                         \le 2I(\mathcal R_X;\mathcal R_Y).        \tag{16}
\]
There is no additive approximation term. Neither record is a deterministic map of just one spatial slice.

Conversely set \(b=2h+1\) and \(d=m/2-b>0\). The four full outer slices in cyclic order \(a_1,a_2,a_3,a_4\) have density proportional to
\[
         T^b(a_1,a_2)T^d(a_2,a_3)T^b(a_3,a_4)T^d(a_4,a_1)
\]
with normalizer \(Z_m\). Given these slices the two records are formed by separate kernels. Bound the two factors of length \(d\) by products of \(\sqrt{T^d(a_i,a_i)}\) at the respective ends using positive semidefiniteness. The resulting product majorant across the two pairs integrates to at most \((\|T\|^b Z_d)^2/Z_m\). Relative entropy to its normalization bounds the mutual information from above. Here \(S_m\ge1\), and \(1\le S_{2d}\le S_d\) gives \(\log S_d\le 2\log S_d-\log S_{2d}=K(d;m)\). Apply YM-R165 at spatial periods \(2m\) to obtain \(K(d;m)\le(2m/u-1)^3K_u(t)\). Thus
\[
     2I(\mathcal R_X;\mathcal R_Y)
        \le4\log S_d-2\log S_m
        \le 4(2m/u-1)^3 K_u(t),\qquad 1\le u\le d .                \tag{17}
\]
The reference \(K_u(t)\) uses time \(u\) and spatial periods \(2u\).

For \(t/\log M\to a>0\), \(M\to\infty\), require one fixed positive integer multiplier \(L\) before asking for frequent hits. Allow an enlargement to even \(L\) for the record tests. By (16), either \(k(\mathcal R_X,\mathcal R_Y)\le1/40\) or \(I(\mathcal R_X;\mathcal R_Y)\le1/80\) implies \(50Z_m^2\le53 Z_{2m}\). Conversely, a physical hit at \(m_0=L_0 M\ge512\) on that same mesh gives \((1699/100)K_{m_0}\le99/100\). Use \(m=6j m_0\), \(u=m/3\) in (17), with \(j\) a sufficiently large fixed integer. Eventually \(u\le d\) by (1), and YM-R134L gives \((1699/100)K_u(t)\le(99/100)^{2j}\). For instance \(j=600\) works since \((99/100)^{600}\le1/400\) by YM-R168 and \(4\cdot5^3/[(1699/100)400^2]<1/40\). Thus both record tests follow after this fixed enlargement.

The same exact reconstruction works for the Gaussian observation on two disjoint moving fronts away from the source slice \(U\). Use one collar around each crossing, oriented away from the source. On the physical links with central crossing \((x,g,y)\), the signal is \(\sqrt t(e^s x+e^{-s}(g.y))\), with an independent standard Gaussian added in real quaternion coordinates. The rotation by the actual temporal links gives the lifted cut law because the adjoining projected transfers are independently site invariant at their ends, as in YM-R173. This observation is a local randomized function of the two reconstructed crossings. Its mutual information with \(U\) is at most the information of the two records with \(U\), for every finite \(s\). This comparison uses no tensorization premise for a Gaussian posterior.

## Not done / not checked

GAP: the record law can retain a common phase across many cells. A small expected count of continuous variables and a subextensive entropy charge do not give small total wall, tag or exception information. The exact reconstruction kernels use integrated Wilson densities and could be difficult to evaluate. We prove no physical seed, continuum limit or mass gap.

## Resume here

Seek a bound on the actual conditional information of the cap tags and exception records after the walls are given. The exceptional contribution must be controlled on the scale of the total test before simplifying the exact split.
