# YM-SEED58. Wilson strip moments and a larger smooth-face estimate

## Result

On the ordinary periodic \(4s,8s,8s,8s\) SU(2) Wilson torus let \(M=\lfloor\beta^{1/12}\rfloor,\ \delta=\beta^{-1/2}\). Fix \(2<A<3\). For sufficiently large \(\beta\) let
\[
                       M^2\le T\le\min(s,M^A)
\]
be integral. Use probability Haar with density proportional to \(e^{-\beta S}\), \(S=\sum_p(1-\operatorname{Re}U_p)\) in unit quaternions. For every fixed finite \(k\ge2\) the following estimates hold.

* Every coordinate rectangle of width one and length at most T has holonomy U with \(\|\operatorname{dist}(1,U)\|_k\le C_k\delta\sqrt T\), using geodesic distance. This also bounds an ordinary coordinate-tree chord in a cube of side T.
* For a cube of \(\ell\) sites per side with \(c_0 T\le\ell\le T\), take distinct internal faces with specified orientations and internal paths of length at most \(C_0\ell\) from a common root to their starting corners. Use deterministic real weights with \(\|e\|_{\ell^2}\le C_0\ell^{-2}\). Then
\[
       \boxed{\displaystyle
       \left\|\sum_p e(p)\sqrt\beta\,
               \operatorname{Im}(g_p U_p g_p^{-1})\right\|_k
                                                \le C_k/\sqrt T .} \tag{1}
\]
* In any fixed coordinate order with frame rooted at the origin take the point score of SEED57b at any face p based at distance at most T. Use radius \(r=\lfloor 2^{-20}T\rfloor\) for its cutoff. Then
\[
                    \|F_i(p)-Z_{v_p,i}\|_k\le C_k/\sqrt T           \tag{2}
\]
for each unit color i.

Constants may depend on the fixed exponent A, moment order and geometry constants. These are unconditional estimates. The upper range approaches \(\beta^{1/4}\) with a fixed power loss. The proof does not establish the endpoint.

## Labels

**Conjectured** pending independent review. **Source-claims** for R161b, SEED4, SEED51, SEED53, SEED56 and SEED57b. Author-side readers checked the modified-tree lower estimate and the induction. Paper only.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in R161b-joint-heat SEED4-first-mask SEED51-prediction SEED53-plane SEED56-rectangles SEED57b-pairs
do
    git show aef8f9fd7:"$N/YM-$f.md" | grep -n '^###'
done
~~~

### 1. Improve the lower open integral

Keep the pressure comparison and both trees of SEED56. Extend its denominator estimate (5) to \(M^2\lesssim\ell\le M^3\). In an open cube B with side between \(\ell\) and \(2\ell\) let y denote the chord logarithms, set to zero on the tree, \(q(y)=\|C_B y\|^2/2\) the linearized energy and \(Q_B=C_B^* C_B\) on chord coordinates. Write \(G_B\) for the corresponding Gaussian normalization including the Haar density at zero as in SEED56 §1. It is independent of the tree by that section's unimodular comparison.

Use the R161b modified boundary tree and sample the trial law of SEED56 §3. Boundary chords D are independent uniform Euclidean balls of radius \(\delta\). The remaining chords I are an independent Gaussian vector of precision \(\beta(Q_B)_{II}\), truncated symmetrically at a small fixed maximum length. Before truncation, every scalar chord variance in I is at most \(C\ell/\beta\) except possibly for the \(O(\ell^3)\) edges entering the top layer, where it is at most \(C\ell^2/\beta\). Indeed the paths for a chord wholly below or wholly in the top exchange a single step across at most \(C\ell\) distinct faces by R161b §1. In the linearized model the chord equals their signed sum of curls. Squaring gives the variance bound by duality in the curl norm, also with boundary chords set to zero. Only entering edges need the \(C\ell^2\) swaps of the modified tree. A union bound leaves Gaussian mass at least one half. Thus
\[
       E\|y\|^2\le C\ell^5/\beta,\qquad
                   E\sum_e |y_e|^4\le C\ell^7/\beta^2 .
\]
Expand the scalar face action in exponential coordinates to cubic order. The quadratic is q, and the absolute fourth-order remainder sums to at most \(C\sum_e|y_e|^4\) by bounded incidence and bounded fourth derivatives on the chart. The whole cubic is odd under joint sign reversal of D and I and integrates to zero. The mixed boundary quadratic also has zero mean. Consequently
\[
 E[\beta S_B-\beta q(y_I,0)]
                 \le C(\ell^3+\ell^7/\beta)\le C'\ell^3 .
\]
The logarithmic Haar loss costs at most \(CE\|y\|^2\). Apply Jensen to the remaining density ratio as in SEED56 (5). The boundary volume and Gaussian normalization retain at least
\(\tfrac12 e^{-C\ell^3}\sqrt{\det Q_B/\det (Q_B)_{II}}\ge\tfrac12 e^{-C\ell^3}\)
relative to \(G_B\) by R161b (6). Thus \(Z_B^D\ge G_B e^{-C'\ell^3}\) throughout this range.

### 2. From a preliminary strip estimate to a point score

Suppose (1) is available at T for every fixed choice of the geometric constants. In particular take \(c_0\) small enough that \(16r\ge c_0 T\). The proof applies to any fixed ordering of the four axes with constants uniform over the 24 choices. Assume also that every framed link needed within radius \(T+4r+8\) has distance from identity bounded in \(L^k\) by \(C_k u\) for every fixed k, where
\[
                          Tu\le C/\sqrt T .                        \tag{3}
\]
Use coordinate paths on the lift from the origin. These paths and the incidence expansions fit without ambiguity since \(T\le s\) and the shortest period is \(4s\). Take the cochains \(v_p,w_p,e_p\) of SEED57b §1 with the present radius r. In particular
\[
        e_p=\delta_p-d_1v_p-d_2^* w_p,\quad
  \|e_p\|_{\ell^1}\le C,\quad \|e_p\|_{\ell^2}\le C r^{-2},
       \qquad\|v_p\|_{\ell^1}+\|w_p\|_{\ell^1}\le C r.
\]
In the exact residual decomposition there, apply (1) to \(e_p\) on a cube of side \(16r\), with local coordinate paths from the base of p. The common rotation back to the original frame preserves norm. Each relative path product uses \(O(r)\) original framed links, costing \(C_k r u\) after pairing with the scaled faces by Hölder and SEED4 (6). For \(F_i(d_1v_p)-Z_{v_p,i}\), the error per incidence is bounded by \(C_k u\) because its prefix rotation uses boundedly many framed links. For \(\langle w_p,d_2 F_i\rangle\) the analogous error per cube is \(C_k(u+\delta)\) by the two three-face products in SEED53 §3. Thus the point residual costs at most
\[
                 C_k(T^{-1/2}+r u+r\delta)\le C'_k T^{-1/2}
\]
by (3) and \(T\le M^3\). This proves (2). In particular it uses a preliminary bound on the framed links, before proving the stronger strip estimate at T.

### 3. From point scores back to strips

Take a coordinate strip of length \(m\le T\) and width one. Start at the lower corner of the strip with both axes positive, using translation, conjugation and inversion as needed. Choose the short direction first in the coordinate paths. No exchange of temporal and spatial periods is required. In the step exchanges of SEED53 §3, commuting the final short step through the run of length m gives the rectangle up to inversion or change of base. Its factors are faces framed by the coordinate paths along that run with a common orientation. Equivalently multiply the based faces along the strip in the telescoping order, canceling shared links. All their bases \(x_p\) lie on one straight run within distance T.

For these faces P write \(F(p)\) for the three-vector of scaled components. With fixed signs \(\epsilon_p\), the quaternion product obeys
\[
 \left\|U-1-\delta\sum_{p\in P}\epsilon_p F(p)\right\|_k
                  \le C_k\delta^2 m^2                              \tag{4}
\]
in the chosen base and orientation. Indeed telescope the product, charging the differences between each used prefix and 1 by the sum of the preceding face deviations. Their pairwise products have norm \(O_k(\delta^2)\) by SEED4 (6), as do the individual real-part deficits. This controls the full distance from 1 even for angles near \(\pi\).

Use (2) on each summand. The residual sum costs \(C_k m/\sqrt T\). The score sum is one score with deterministic cochain \(\sum_{p\in P}\epsilon_p v_p\). SEED57b (6) bounds its \(L^k\) norm by \(C_k\sqrt m\) because
\[
 \left\|\sum_{p\in P}\epsilon_p v_p\right\|_{\ell^2}^2
 \le C\sum_{p,q\in P}(1+|x_p-x_q|_\infty)^{-2}\le C' m .
\]
Here the point potentials have the same inverse-cube bound as in SEED57b (5), so their absolute convolution has inverse-square decay. Only the summation on a one-dimensional run is used. Since \(\delta T^{3/2}\le1\), (4) gives the claimed \(C_k\delta\sqrt T\) for chord distance, hence also for geodesic distance by the factor \(\pi/2\).

In the ordinary coordinate tree any positive framed link equals, up to conjugations, a product of at most three such width-one rectangle holonomies. To see this, group the swaps according to the later coordinate run being crossed. Prefixes before a run are common, the swaps within it telescope, and a negative run gives the reversed strip. The bound on the distance passes through by the triangle inequality. This argument uses no independence.

### 4. The initial scale and the next pressure comparison

For \(T=M^2\), (1) is SEED56. A preliminary framed link bound \(u=C\delta T\) in the sense of (3) follows from the ordinary swaps and the one-face moments, including the stated extra margin. Here \(\delta T^{5/2}\le1\). Thus §§2–3 prove (2) and the rectangle estimate at \(M^2\).

Assume all estimates proved through \(M^a\) with \(2\le a<3\). Pick
\[
             a<b<(12+2a)/6,\qquad M^a<T\le\min(s,M^b)
\]
and choose \(\varepsilon>0\) so \(6b+4\varepsilon<12+2a\). Subdivide each width-one strip of length at most \(2T\) into \(O(T/M^a)\) pieces of length at most \(\lfloor M^a\rfloor\). The induced loop product uses conjugations at the seams, which preserve length. The previous bound and the triangle inequality give
\[
      \|\operatorname{dist}(1,U)\|_k\le C_k\delta T/M^{a/2}.         \tag{5}
\]
This holds for the positive framed links of §2 and for the ordinary chord logarithms in every pressure cube of side between \(\ell\) and \(2\ell\) by §3. For the latter use the tree rooted at its own corner. These moment bounds are under the original periodic law.

In the occupied pressure cube of SEED56 §5 restrict the maximum ordinary chord length to
\[
             u_*=M^\varepsilon \delta T/M^{a/2}.
\]
By (5), for every fixed D the complement has probability at most \(C_D M^{-D}\) on that single cube in the original torus. Indeed use a union bound over \(O(T^4)\) chords and the predecessor bound at a fixed order exceeding \((4b+D)/\varepsilon\). This is a finite induction on exponents proving the estimates for all fixed moments at each stage. No constants uniform in the moment order are required. The choice of exponents gives
\[
       \beta T^2 u_*^4\le C,\qquad T^3 u_*^2\le C .                \tag{6}
\]
For the second inequality use \(5b+2\varepsilon<12+a\), a consequence of the first strict exponent constraint and \(b>a\). In particular (3) is available with \(u=u_*\).

We verify the inserted upper bound, writing X for the vector in (1). Gauge the ordinary tree to one in the open cube. With \(\xi=\sqrt\beta Q_B^{1/2}y\), SEED56 (2) and quadratic slack \(1/\ell\) give on the restriction
\[
             \beta S_B\ge(1-1/\ell)|\xi|^2/2-C\beta\ell^5 u_*^4 .
\]
Indeed the squared nonlinear face error is at most \(C\ell^4 u_*^4\). The additive cost is \(O(\ell^3)\) by (6). For the linear measurement K of SEED56 §2 we have \(\operatorname{rank}K\le3,\ \|K\|\le C\) and
\[
       |\ell^2 X-K\xi|\le C(\sqrt\beta\,\ell^2u_*^2+\ell u_*|\xi|).
\]
The first term is the rotated nonlinear error and the second uses the path lengths for the rotation of the linear curl. Thus the squared error contributes \(O(\ell^3)+O(1/\ell)|\xi|^2\) by (6). Bound the chart density by its value at zero, take c small in the insertion and integrate the Gaussian as in SEED56 (4). The fixed-rank precision loss and the \(O(1/\ell)\) loss in all directions cost \(O(\ell^3)\) in the logarithm. This proves
\[
    \int 1_{\{\max|y_e|\le u_*\}}
           e^{-\beta S_B+c\ell^4|X|^2}\,dH_B\le G_B e^{C\ell^3}.    \tag{7}
\]

### 5. Finish the induction

Use the site-reflection slots and thin intervals of SEED56 §§4–5. The conditions \(\ell\le s,\ \ell\ge c_0 M^2\) permit exactly that placement, including the possible long last gap in each axis. Apply the reflections to the entire insertion, including the restriction on the tree in the occupied cube. Each reflected cube has the same upper bound (7) by change of variables. Use §1 in its denominator and retain the SEED56 rectangle estimates in the gaps. Thus (7) of SEED56 gives, in the original periodic law,
\[
    E[1_{\{\max|y_e|\le u_*\}}e^{c\ell^4 |X|^2}]\le e^{C\ell^3}.
\]
Here the restriction refers only to the initial occupied cube containing the insertion. Reflection uses its whole support. No estimate on the probability of a joint restriction over all slots is needed. Integrating the restricted tail gives \(C_k\ell^{-1/2}\) in \(L^k\). On the complement use \(\|X\|_{2k}\le C_k\) by SEED4 (6) and \(\|e\|_{\ell^1}\le C\), and take \(D>bk\) in the single-cube probability bound above. This proves (1). Apply §2 with (5)–(6), then §3, to prove (2) and the improved strip bound through \(M^b\).

For instance one may use \(b=(a+3)/2\) until passing the requested A, truncating the last step at A. The induction is finite for every fixed \(A<3\). At each step the previous scale is used on the very same torus since \(s\ge T\). This completes the proof.

## Not done / not checked

**GAP:** The iteration does not give an exponent uniform as A approaches 3. The estimates pertain to ordinary moments, with no replacement of the true posterior by an open-box measure. They give neither conditioning-uniform bounds nor a gap at a running physical scale.

## Resume here

For the fixed residual at the origin of SEED57e, enlarge only the radius of the auxiliary point score and use (2). The difference of the two scores has an unconditional cost from the inverse-cube tail. Apply this before conditioning so the original posterior, derivatives and response expansion remain unchanged.
