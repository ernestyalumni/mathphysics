# YM-R186 | An exact discrete separator for a Wilson crossing

## Result

Use the ordinary four-dimensional periodic fundamental \(SU(2)\) Wilson measure. At \(t/\log M\to a>0\), time period \(m=LM\) and spatial periods \(2m\), put \(V=(2m)^3\). For sufficiently large \(M\) there is a random **finite binary string** \(S\) formed from a collar of one temporal crossing and private fair bits, with the following properties.

* Given \(S\), the complete central crossing is independent of the exterior, including both full spatial end slices of the collar.
* There is a prefix-free encoding with expected length at most
  \[
                C V\,t^{-3/160}(\log t)^{7/4}=o(V).
  \]
  All wall observations, cap labels, flags and refinements are included. There are no shared continuous labels. The expected number of private fair bits needed to draw the labels is also \(o(V)\).
* The length has an exponential tail on the scale specified in section 5. It need not be bounded on every path. The exact representation retains the full countable alphabet.

For opposite disjoint collars the cost \(K_m\) is at most twice the mutual information of the two strings, with no additive error. This upper bound can still grow with the box. A frequent small cost or small mutual information of the strings is equivalent to a frequent six-percent test after a fixed enlargement of the length. We have no small **total** entropy estimate at physical scale.

## Labels

**conjectured**. Paper argument developed with a parallel Codex investigation. We use the uniform comparison on a product of admissible ends from YM-R183, the joint price estimate from YM-R177 and the growth estimates of YM-R134L and YM-R165. No measurement or formal verification. The encoding assumes exact conditional probabilities and integrated kernel values. It is an existence argument and gives no computational complexity bound.

## Evidence

### 1. A cut through the unnormalized density

Use probability Haar on positive links and unit quaternions with price \(c_p=1-\operatorname{Re}U_p\) on each elementary face. Keep one orientation per face. Fix large \(t\) and use the parameters of YM-R183
\[
 \ell=\lfloor t^{1/40}/2\rfloor,\qquad R=2\ell,\qquad
 h=\lceil R^{1/4}(\log t)^{3/4}\rceil,\qquad
 N=R^3(h+1),\qquad s=N\log t/t .                                  \tag{1}
\]
Thus \(2\le h\le R\le t^{1/40}\) eventually. The construction also works with three unequal spatial periods \(N_j\ge2\ell\), with \(V=\prod_jN_j\), when the time circle has room for the collar.

On each spatial circle take \(\lfloor N_j/\ell\rfloor\) intervals, distributing the remaining steps among them. The cell side lengths belong to \([\ell,R]\). Call a vertex on a grid plane a wall vertex. A column consists of one cell and its time layers from \(-h\) through \(h+1\) inclusive. The wall links \(W\) are the spatial links with both endpoints on the walls and the temporal links at wall vertices, including the two spatial end layers and all \(2h+1\) temporal steps.

Use the following two disjoint lists of raw variables.

* The exterior \(A\) contains both full spatial end slices and all links outside the collar. Write \(e_i\) for the nonwall spatial data on the two ends of column \(i\). Write \(W^\partial\) for the wall links in those same two end slices.
* The center list \(B\) consists of \(W^\circ=W\setminus W^\partial\) and, for every column \(i\), \(z_i=(x_i,g_i,y_i)\). Here \(x_i,y_i\) are the nonwall spatial edges at times \(0,1\), and \(g_i\) consists of all interior temporal links from \(0\) to \(1\). Thus the entire central crossing is a function of \(B\).

Integrate out all other interior links. A face in the collar involving a nonwall edge belongs to one column, since a unit square cannot touch two distinct open cell interiors. Assign each face made only of wall links to one of its incident cells by a fixed rule. Include all spatial faces of the two caps in this assignment of collar faces. Faces outside the collar depend only on \(A\). The joint density of \(A,B\) therefore has the exact form
\[
              \frac{L_{\rm out}(A)}{Z}
                    \prod_{i=1}^{n} L_i(W_i,e_i,z_i),              \tag{2}
\]
where \(n\le C V/R^3\), \(W_i\) denotes the relevant local wall links, \(Z\) is the full normalization, and \(L_i\) integrates the assigned column weights. For convenience include all wall links on that cell in \(W_i\), even if a wall-only face was assigned elsewhere. These local lists may overlap. Equation (2) uses each physical Haar variable just once. The functions \(L_i\) are continuous and strictly positive.

For fixed walls and caps, the \(z_i\) are independent and their conditional densities are the normalized \(L_i\). Transferring wall-only factors between neighboring columns has no effect on these densities. In particular the central temporal links have their actual kinetic weight, as in YM-R183 (9). No independence of the cap data or of the wall histories is assumed.

### 2. A discrete wall and a common column term

Partition each of the four real components of a unit quaternion in \([-1,1]\) into dyadic intervals of length \(2^{-b_0}\), where \(b_0=\lceil4\log_2 t\rceil\), using a fixed tie convention. Intersect with the unit sphere and choose one fixed unit representative in each nonempty cell. Each link costs at most \(4(b_0+1)\) bits. Emit these labels for every link of \(W\), once per physical link. Write \(\bar W\) for their representatives. The event specifying the wall labels factors between \(A\) and \(B\), because every marked variable belongs to just one of those two lists.

For one column suppress the index. Let
\[
          L^0(e,z)=L(\bar W,e,z),\qquad
          \delta_t=C t N\,2^{-b_0}.
\]
Here and below the local wall list is understood. For all data consistent with the labels,
\[
              e^{-\delta_t} L^0(e,z)\le L(W,e,z)
                                      \le e^{\delta_t} L^0(e,z).   \tag{3}
\]
Indeed a product of unit quaternions changes by at most the sum of the chord changes of its factors, also for inverse factors. The price difference is bounded by the same quantity. Every changed link moves by at most \(2\cdot2^{-b_0}\) and there are \(O(N)\) faces. Bound the exponent before integration. This proof applies as well to the full price on either half-cylinder, including all wall faces. In particular the unmultiplied change in that price is \(O(N2^{-b_0})=o(s)\). The estimate is local to a column, so the mesh does not depend on \(V\).

We state precisely the YM-R183 input used at the **representative** wall. For each of the two half-cylinders of height \(h\), the cap has a discrete tag, with at most
\[
                     C(1+R\log t/h)^3\log t                       \tag{4}
\]
bits, computed from the actual nonwall cap and the representative wall only. Use the surface frames, the first-direction interior trees and the continuous cutoff logarithms of that note. In the relative spatial edge space project onto \(\ker G^*\) for the interior gradient \(G\). Quantize the coefficients of the projected cap on the eigenmodes \(\sqrt\lambda\le A_0\log t/h\) of the curl square there, in bins of width \(t^{-4}\). Here \(A_0\) is a sufficiently large fixed constant. The cubical difference spectrum bounds the number of modes by \(C(1+R\log t/h)^3\), and the coefficient range is \(O(R^{3/2})\). A fixed tie rule gives the emitted tags. Since \(\bar W\) is specified in the record, the remaining event defining a tag is a constraint on the exterior alone.

For each fixed pair of tags use the closed tag intervals to define the admissible cap set \(E_*\) and center set \(B_*\) of YM-R183 sections 3–4. In each half these are projections of the paths with price at most \(s\) and outer cap in the closed tag. Take the products of the two cap projections and the two central spatial projections, allowing every central temporal field \(g\) in the latter product. These sets are compact by the continuous cutoff used for tags. A path with both half prices at most \(s\) at the representative wall witnesses \(e\in E_*\) and \(z\in B_*\).

For a fixed constant \(C_*>0\) sufficiently large, put \(\eta=C_*t^{-1/20}\). The uniform estimate of YM-R183 (8)–(10) gives
\[
       L^0(e,z)L^0(e',z')\le e^\eta L^0(e,z')L^0(e',z),
              \qquad e,e'\in E_*,\quad z,z'\in B_* .              \tag{5}
\]
It applies to arbitrary specified walls when the indicated cap and center values are admissible. The logarithmic estimate uses the cancellation of the common Dirichlet determinant, small differences of the tagged cap modes and attenuation of the remaining modes in the quadratic inverse. The extension from cheap pairs to their full projected product uses a cheap partner for each end, bounding both exchanged quadratic minima by the two original minima and the mixed error. It is essential here that (5) holds on that full product. Here \(H_\pm\) in YM-R183 are the **exact** compact integrals of section 2 there. The quadratic integrals approximate them with two-sided relative error in (7), and the error is included in the log ratio in (8). Indeed, for the representative walls, up to a positive factor depending only on those walls,
\[
 L^0(e,z)=H_-(e_-,x)L_{\bar W}(x,g,y) H_+(e_+,y).
\]
This follows by separate integration on the two open halves. The factor for the middle step contains just the crossing faces involving the temporal links. Normalizing in \(z\) cancels in the ratio, as do the exact central kinetic factors and the assigned wall-only factors.

On each fixed wall and tag label let \(p_*\) be the normalization with respect to \(dz\) of
\(\mathbf 1_{B_*}(z)\max_{e'\in E_*} L^0(e',z)\).
If the maximum is over the empty set or the integral is zero, set the common term below to zero. Otherwise let \(L^0(e,B_*)=\int_{B_*}L^0(e,z')\,dz'\). For \(e\in E_*\), \(z\in B_*\), (5) and its reverse give
\[
        e^{-\eta} L^0(e,z)
                  \le L^0(e,B_*)p_*(z)\le e^\eta L^0(e,z).         \tag{6}
\]
For example, maximize the expression containing \(e'\) at a fixed \(z\), bound the other occurrence by its maximum at \(z'\), and integrate in \(z'\). Exchanging the two points gives the other inequality. The maximum is continuous before restricting to \(B_*\), by compactness. There are only finitely many wall and tag choices at each size. If \(E_*\ne\varnothing\) and the normalizer vanishes, \(B_*\) is Haar null by strict positivity. In that case the original event with these labels and \(z\in B_*\) has probability zero, by the density in (2). The union of these exceptional null cases over the finitely many choices stays null.

Split \(L=L(W,e,z)\) as
\[
 \begin{aligned}
       G_{\rm col}(e,z)&=e^{-2\eta}\mathbf1_{E_*}(e)
                                     L^0(e,B_*)p_*(z),\\
       D(W,e,z)&=L(W,e,z)-G_{\rm col}(e,z).                     \tag{7}
 \end{aligned}
\]
For fixed labels the first term is a product of an exterior function and a center function. By (1), \(\delta_t=o(\eta)\). Thus (3) and (6) show, for all sufficiently large \(t\),
\[
       0\le G_{\rm col}\le e^{-\eta+\delta_t} L,\qquad
                         c\eta L\le D\le L.                       \tag{8}
\]
The extra shrinkage in (7) gives the lower bound on the residual everywhere, including outside the admissible product. On the admissible product with positive normalizer,
\[
                  G_{\rm col}/L\ge e^{-3\eta-\delta_t}.           \tag{9}
\]

### 3. Exact discrete refinement of the residual

Fix the column's wall and cap labels. Write
\[
           a=(e,W^\partial_i),\qquad y=(z,W^\circ_i)
\]
for its exterior and center arguments. Any wall value below must agree with the already specified coarse label. On the exterior side also fix the one bit \(\mathbf1_{E_*}(e)\). This bit is required for the residual only. Within this stratum and for fixed \(y\), the common term in (7) is either identically zero or positive with logarithmic oscillation controlled by that of \(L^0(e,z')\) uniformly in \(z'\). This follows by integrating over the fixed \(B_*\). In particular one need never differentiate a tag rule or an eligibility indicator.

At level \(j\ge0\), take the product dyadic intervals on \(a\) of length \(2^{-b_0-j}\), intersecting them with the stratum, including its cap tags and prescribed wall labels. Use nested partitions with the same tie convention. Let \(C_j(a)\) be the resulting nonempty cell containing \(a\). The number of exterior links in this local list is \(O(R^3)\). Two points \(a,a'\) in one cell have
\[
 \begin{aligned}
    |L(a',y)-L(a,y)|&\le (e^{\epsilon_j}-1)L(a,y),\\
    |G_{\rm col}(a',y)-G_{\rm col}(a,y)|
                          &\le(e^{\epsilon_j}-1)G_{\rm col}(a,y),
              \qquad \epsilon_j=C tN\,2^{-b_0-j}.
 \end{aligned}
\]
The proof is the price estimate of (3) with the new varying coordinates. Thus (8) implies
\[
          |D(a',y)-D(a,y)|\le 2^{-j-1}D(a,y)                      \tag{10}
\]
eventually, since \(tN2^{-b_0}=o(\eta)\). All estimates hold uniformly over the center coordinates compatible with the labels. In particular the thin boundaries of the exterior strata do not require special precision.

For each nonempty cell let
\[
      d_j(C,y)=\inf_{a'\in C} D(a',y),\qquad d_{-1}=0 .
\]
Within a stratum \(D\) is continuous in \(a'\) for every fixed \(y\). The infimum can be taken over a fixed countable dense subset of \(C\), which proves Borel measurability in \(y\) even for cells that are not closed. There are only countably many cells over all levels and labels. The sequence of infima along \(C_j(a)\) increases and by (10) converges to \(D(a,y)\). Consequently
\[
       D(a,y)=
       \sum_{j\ge0}\ \sum_{C\text{ at level }j}
          \mathbf1_C(a)\,[d_j(C,y)-d_{j-1}(\operatorname{parent} C,y)] .
                                                                    \tag{11}
\]
At level zero the subtracted term is zero. Each summand is nonnegative and is exactly a product across the cut. After level \(j\) the unrepresented fraction of \(D(a,y)\) is at most \(2^{-j-1}\). Equation (11) uses no shared random real value or limit of observations. A single realization of the record will choose just one term of this sum or the common term.

### 4. Sampling and conditional independence

First record all coarse wall labels, and then the two cap tags of every column computed at the specified wall representatives. Conditional on the actual path, mark each column independently as follows.

* Use the common label with probability \(G_{\rm col}/L\).
* Otherwise mark a failure, record the eligibility bit and draw \(j\ge0\) with probabilities
  \[
             \frac{d_j(C_j(a),y)-d_{j-1}(C_{j-1}(a),y)}{D(a,y)} .
  \]
  Record \(j\) and the exterior dyadic cell at that level. The eligibility, initial labels and nested dyadic indices identify the cell and its parent.

These probabilities depend on original collar variables only. Equation (8) permits the division, and (11) proves normalization and almost sure finiteness. In particular
\[
       \Pr(j>u\mid\text{path},\text{failure})\le 2^{-u-1}
                                     \qquad(u=0,1,\ldots).         \tag{12}
\]
This is a stochastic marking of the true law. Averaging the marks restores the original density exactly.

Fix an emitted string, denoted by \(s_0\). In (2) multiply each \(L_i\) by the probability of the corresponding local mark, together with the indicators selecting the initial wall and tag labels. A common mark replaces \(L_i\) by the separated common term of (7). An exceptional mark replaces it by its single summand of (11). The cap tag indicators use only the exterior after the discrete wall labels have been fixed. The wall label indicators split between the two lists. Hence the joint density of \(A,B\) and this string is
\[
                         Z^{-1} f_{s_0}(A)\,g_{s_0}(B)             \tag{13}
\]
for nonnegative measurable functions. Multiple factors may refer to the very same raw wall values. Each such value is on just one side in (13), so taking the product does not reconnect the two sides. Consistency of simultaneous refinements of an exterior wall is imposed on that exterior coordinate, with a single Haar integration. Center-side functions of different columns may still interact through a shared inner wall.

For every string of positive probability, normalizing the two factors proves conditional independence. Assign an arbitrary fixed kernel at strings of probability zero. The \(B\) factor then gives a probability kernel to reconstruct the complete central crossing, including the unquantized values of its central wall links. Summing (13) over the countable alphabet is valid by nonnegativity. It follows that the reconstruction has zero error after the string is drawn. No assertion of independence between different columns given the string is needed.

### 5. Expected code length and concentration

Let \(F_i\) be the failure flag and \(H_i\) the event that one of the two true half-cylinder prices of column \(i\), using all faces including the walls, exceeds \(s/2\). By (3) and the comment after it, on \(H_i^c\) the actual paths with the wall links replaced by the representatives have prices at most \(s\) on both halves. The unchanged \(e_i,z_i\) then satisfy the eligibility tests at the representative wall, using the closures of the emitted tag intervals. Equation (9) shows almost surely
\[
                   \Pr(F_i=1\mid\text{path})\le C\eta+\mathbf1_{H_i}.
                                                                    \tag{14}
\]
This uses the lower comparison on the admissible product, not just an upper bound on the common term.

We need a joint bound for these exceptional paths. By YM-R177 (1), for any set \(D'\) of distinct faces of the full torus,
\[
                     \mathbb E \exp\left(\frac t2\sum_{p\in D'}c_p\right)
                                             \le e^{C|D'|}.
\]
This is the joint Wilson moment from softening all four-cells incident to the specified faces and using trace Hölder and the total price bound of YM-R83d. On the physical trajectory the restricted proof of YM-R174 (3) suffices as well. For any prescribed \(u\) distinct columns, take \(D'\) to be the union of all their half-cylinder faces. Its size is at most \(C uN\). A face can occur in at most four of those cylinders, including at grid intersections. For a temporal face the two transverse spatial coordinates can each lie on one of two adjacent cell boundaries. A spatial face has at most one such transverse coordinate. The two halves of a single column do not overlap in faces. Thus if every selected \(H_i\) occurs, the total distinct price in \(D'\) is at least \(us/8\). Exponential Markov gives
\[
                \Pr\left(\bigcap_{i\text{ selected}} H_i\right)
                            \le e^{-c u N\log t}=:p^u             \tag{15}
\]
for sufficiently large \(t\). This estimate is under the original measure. It makes no assumptions about independence of neighboring columns. In particular \(\Pr(F_i=1)\le C'\eta\).

For each cell of spatial side lengths \(l_j\) define
\[
 n_i=\prod_j l_j,\qquad v_i=\prod_j(l_j-1),\qquad
               k_i=\sum_j l_j\prod_{b\ne j}(l_b-1).
\]
The number of wall links, counted once on the torus, is the sum over cells of
\[
                (2h+2)(3n_i-k_i)+(2h+1)(n_i-v_i).
\]
There are \(k_i\) spatial edges touching the cell interior and \(v_i\) interior vertices. This gives \(O(Vh/R)\) wall links, with \(O(\log t)\) bits each. Using (4) for both cap tags, and one flag bit per column, the initial and flag part uses at most
\[
           B_0=C V\left(\frac{h\log t}{R}
                         +\frac{(\log t)^4}{h^3}+\frac1{R^3}\right)
                                                                   \tag{16}
\]
bits. Use fixed widths and a fixed column ordering known at the specified box and coupling.

A failure uses one eligibility bit, a unary code of length \(j+1\) for its level and the level-\(j\) coordinate indices on \(O(R^3)\) exterior links of that column. Even retransmitting the local cap wall indices costs at most \(C R^3(\log t+j+1)\) bits in total on that column. Fixed initial fields followed by the flagged entries with these lengths are prefix-free. If \(Q\) is the emitted bit length, then
\[
 \begin{aligned}
   Q&\le B_0+C R^3\log t\sum_i F_i(1+j_i),\\
   \mathbb E Q&\le B_0+C V\eta\log t
                   \le C' V R^{-3/4}(\log t)^{7/4}.                 \tag{17}
 \end{aligned}
\]
Set \(j_i=0\) on success. This uses (12), (14) and (15). The factor \(R^{-3/4}\) is of order \(t^{-3/160}\). For the randomization itself, compare successive independent fair bits of a uniform number with the cumulative intervals for the common mark and the failure levels. Conditional on an interval of probability \(q>0\), the chance that \(b\) bits do not yet determine it is at most \(\min(1,2^{1-b}/q)\), by the two endpoints. Thus the expected bit count is at most the entropy in bits of the categorical law plus a universal constant. That entropy is bounded uniformly by (12), for instance by comparison with the unary code for the level and one flag bit. The cell index at the chosen level is then deterministic. These private draws use \(O(n)\) expected bits and transmit nothing beyond the stated labels. The reconstruction kernel can use its own independent randomness. There is no finite-bit cost assertion for generating a continuous field from this kernel.

There is also a tail estimate. Fix \(0<\theta<\log 2\). By (12) the conditional exponential moment of \(1+j_i\) at a failure is bounded uniformly. Thus by (14), independence of the private draws given the path, and expansion of the product using (15),
\[
 \begin{aligned}
   \mathbb E\exp\left(\theta\sum_i F_i(1+j_i)\right)
       &\le \mathbb E\prod_i[1+C_\theta(\eta+\mathbf1_{H_i})]\\
       &\le (1+C_\theta\eta+C_\theta p)^n
        \le \exp(C'_\theta n\eta).
 \end{aligned}
\]
Increasing constants in (17), for \(u\ge0\) this yields
\[
          \Pr\left(Q>C V R^{-3/4}(\log t)^{7/4}
                             + C' u R^3\log t\right)\le e^{-u}.    \tag{18}
\]
A finite truncation based on (18) would introduce an error. The exact separator uses (11) without truncation.

### 6. The two-record test

Take even \(m=LM\), spatial periods \(2m\) and coupling \(t/\log M\to a>0\). Apply the construction near the crossings starting at times \(0\) and \(m/2\), with independent private randomization. The collars are disjoint eventually. Denote the two time slices by \(X,Y\) and the strings by \(S_X,S_Y\).

Conditioning on one string, its center variables are independent of the exterior by (13). In particular they are independent of the other collar and its private draws. Applying this on both sides shows that given the two strings the two centers have separate laws, each depending on its own string only. Thus one may reconstruct \(X,Y\) by separate probability kernels from the two strings. The countable string distribution is the actual one induced by the Wilson path and the marks.

For a joint law \(p\), write \(k(p)\) for minus the logarithm of the affinity between two independent copies and their exchange of second sides. Separate probability kernels decrease \(k\) by Cauchy–Schwarz on fibers. Also \(k(p)\le2I(p)\), by the overlap of the pointwise square-root kernel with the product of the square roots of the marginals, as in YM-R177 section 4. Let \(T\) be the physical transfer of YM-R172, \(Z_j=\operatorname{Tr}T^j\), \(s_j=Z_j/\|T\|^j\) at the same spatial periods. The density of \(X,Y\) is \(T^{m/2}(x,y)^2/Z_m\), so \(k(X,Y)=K_m=2\log Z_m-\log Z_{2m}\). We obtain
\[
             K_m\le k(S_X,S_Y)\le2 I(S_X;S_Y)
                            \le 2(\log 2)\min(\mathbb E Q_X,\mathbb E Q_Y).
                                                                    \tag{19}
\]
Information is in nats. The last inequality uses the entropy bound for a prefix-free code, which follows by comparing the law to the normalized masses \(2^{-Q}\) and using Kraft's inequality. In fact any exterior observation has information with the central crossing bounded by the entropy of one string.

Conversely put \(b=2h+1\) and \(d=m/2-b>0\). The two strings are obtained by separate randomized kernels from the two pairs of full outer end slices, since the two interiors conditional on these are independent bridges. In cyclic order \(a_1,a_2,a_3,a_4\) the end slices have density
\[
 \frac{T^b(a_1,a_2)T^d(a_2,a_3)T^b(a_3,a_4)T^d(a_4,a_1)}{Z_m}.
\]
Apply the positive semidefinite diagonal bound to each factor of length \(d\). The resulting product majorant across the two pairs integrates to at most \((\|T\|^b Z_d)^2/Z_m\) by the operator norm. Divergence to its normalization bounds their mutual information from above. Drop \(-2\log s_m\le0\) in the upper bound. Since \(1\le s_{2d}\le s_d\), \(\log s_d\le2\log s_d-\log s_{2d}=K(d;m)\) on spatial periods \(2m\). Apply YM-R165 to this last quantity at \(u\le d\) to get
\[
                  2I(S_X;S_Y)
            \le4\log s_d-2\log s_m
            \le4(2m/u-1)^3K_u(t),\qquad 1\le u\le d .               \tag{20}
\]
Here \(K_u(t)\) uses time \(u\) and spatial periods \(2u\) at the original coupling.

As \(M\to\infty\), require a fixed positive integer length multiplier before frequency. Either \(k(S_X,S_Y)\le1/40\) or \(I(S_X;S_Y)\le1/80\) implies the physical six-percent condition \(50Z_m^2\le53Z_{2m}\). Conversely a physical hit at \(m_0=L_0M\ge512\) on the same mesh has \((1699/100)K_{m_0}\le99/100\). At \(m=6j m_0\), \(u=m/3\), with \(j\) a sufficiently large fixed integer, eventually \(u\le d\). YM-R134L gives \((1699/100)K_u(t)\le(99/100)^{2j}\). The multiplier in (20) is fixed, so both string tests hold. For example \(j=600\) suffices by \((99/100)^{600}\le1/400\) from YM-R168. This proves equivalence after a fixed change of length. In particular one can require an even multiplier for the string tests.

### 7. Why the exact alphabet cannot be finite

Fix any \(t>0\) and an even time period with room for the disjoint collars. All spatial periods are at least two. The physical transfer \(T\) is positive semidefinite, compact and injective on the site-gauge-invariant subspace. For the injectivity, use the unprojected transfer of YM-R172 on that subspace. Its kernel is a strictly positive spatial multiplier on each side times a positive constant times
\(\exp(t\sum_e x_e\cdot y_e)\).
The exponential series converges uniformly at fixed volume. Its quadratic form is a sum of squared integrals against real coordinate monomials with positive coefficients. If it vanishes, the function after spatial multiplication is orthogonal to every monomial. These span a dense subspace on the compact product of unit spheres by Stone–Weierstrass. Thus the original function is zero. The invariant space is infinite dimensional, since all powers of the real trace of one elementary spatial plaquette are invariant and linearly independent. The four link variables of that plaquette are distinct, so the trace has interval support under product Haar.

It follows that \(P=T^{m/2}\) has infinite rank. Write \(P=\lambda\phi\otimes\phi+H\) for a unit top eigenvector, \(\lambda>0\). One can take \(\phi\) strictly positive and continuous. Indeed absolute value does not decrease the top Rayleigh quotient because the kernel is strictly positive, and applying the operator to a nonnegative top vector gives such a representative. The remainder \(H\) has a continuous positive semidefinite kernel and infinite rank. Positivity on finite sets follows from operator positivity by approximating point masses, using full support of Haar. Thus the pointwise square of \(H\) is positive semidefinite by the Schur product theorem. Expanding the pointwise square of \(P\), the integral operator of the opposite-slice density satisfies
\[
           Z_m^{-1}P^{\circ2}\ \succeq\
                   (2\lambda/Z_m)\, M_\phi H M_\phi ,
\]
where \(M_\phi\) is multiplication by \(\phi\). The right side has infinite rank since the multiplier has a bounded inverse. The positive operator on the left must therefore have infinite rank as well.

The opposite spatial field \(Y\) is measurable on the exterior \(A\). Therefore even a single finite-valued separator for the central crossing and exterior would give a finite mixture of product measures for \(X,Y\). Every nonzero component marginal has bounded density, since it is dominated by the corresponding continuous marginal divided by the positive mixing probability. Thus the density kernel would have finite rank, a contradiction. In particular an exact code cannot have a fixed maximum bit length even at a single such box and coupling. The argument excludes finite alphabets, without giving a growing lower bound on expected length.

## Not done / not checked

GAP: the expected bit count in (17) can still diverge. It does not bound the mutual information of the two records by a constant independent of \(M\). The density rate alone is weaker than the paper comparison of YM-R165 and YM-R167 under their stated inputs. The new conclusion is exact conditional independence with a countable separator and a quantitative bit count. Rare marks may carry information on the scale of the physical test. No continuum statement or mass gap follows here.

## Resume here

Study dependencies of the emitted strings across time. In particular, an argument replacing the whole strings by common labels alone needs an absolute bound on the extra information in the eligibility and refinement records.
