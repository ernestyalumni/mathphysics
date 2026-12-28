# YM-SEED54. A local fourth moment from a finite-rank Wilson deformation

## Result

On the ordinary periodic \(4s,8s,8s,8s\) SU(2) Wilson field put \(M=\lfloor\beta^{1/12}\rfloor\) and take \(s\ge M\) with sufficiently large \(\beta\). In an open site cube of side \(\ell\) sites take **distinct** elementary faces, with an orientation and starting corner for each. For every selected face p let \(g_p\) be path transport from a common vertex to that corner. All selected faces and paths lie strictly inside the cube. Assume
\[
 c_0\sqrt M\le\ell\le M,\qquad
   \max_p\operatorname{length}(g_p)\le C_0\ell,\qquad
                     \|e\|_{\ell^2}\le C_0\ell^{-2}
\]
for real deterministic weights e and deterministic paths. Then for
\[
       X=\sqrt\beta\sum_p e(p)\operatorname{Im}(g_p U_p g_p^{-1})
\]
there exist \(c,C>0\) depending only on \(c_0,C_0\) such that
\[
 \boxed{\displaystyle
   \log E\exp(c\ell^4|X|^2)\le C\ell^3,\qquad
                        \|X\|_{L^4}\le C\ell^{-1/2}.}               \tag{1}
\]
The vector takes values in the three imaginary quaternion coordinates. The proof uses site reflection positivity to apply an open-box pressure comparison to a single local observable of the **periodic** law. It costs a surface term. There is no conditioning on an exterior and no divisibility condition on the side lengths.

## Labels

**Conjectured** pending independent review. **Source-claims** for R161b §§1–3 and the site reflection identity in GLUE6ja §2. An author-side reader checked the deformation, reflections and seam costs. Paper only.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
git show 0f007fe5b:"$N/YM-R161b-joint-heat.md" | sed -n '40,126p'
git show 0f007fe5b:"$N/YM-GLUE6ja-static-chessboard-odds.md" | sed -n '45,82p'
~~~

### 1. One modified open integral

Use \(S_B=\sum_{p\subset B}(1-\operatorname{Re}U_p)\) with all elementary faces counted once and probability Haar on the links. Take B to be the cube. Use the pressure tree of R161b with chord logarithms y, linear face curl \(C_B y\), \(q=|C_B y|^2/2\), and \(u=\max_e |y_e|\). Norms of arrays in this section are Euclidean counting norms. R161b (4)–(5) give
\[
        u^2\le C\ell^2 S_B,\qquad |y|^2\le C\ell^4 S_B,
                         \qquad Q_B=C_B^*C_B>0 .                  \tag{2}
\]
Because the common root rotates the output as a whole, \(|X|\) is a gauge scalar and can be computed after setting these tree edges to one. Let \(G_B(\beta)\) be the full tangent Gaussian integral at precision \(\beta Q_B\) including the Haar density at zero as in R161b (7). I claim that
\[
       \int\exp(-\beta S_B+c\ell^4|X|^2)\,dH_B
                                    \le G_B(\beta)e^{C\ell^3}.    \tag{3}
\]

First, \(|X|^2\le 2 C_0^2\beta\ell^{-4} S_B\) by Cauchy–Schwarz. Choose c sufficiently small so the added exponent costs at most \(\beta S_B/4\). Above \(S_B=A\ell^4/\beta\) the integral is bounded by
\[
 e^{-A\ell^4/4} Z_B(\beta/2)
       \le e^{-A\ell^4/4+C\ell^3}2^{d_B/2}G_B(\beta),
\]
by R161b (7), with \(d_B=O(\ell^4)\) the scalar chord count. Fix a sufficiently large absolute A.

On the remaining region (2) gives \(u\le C_A\ell^3/\sqrt\beta\). Thus \(S_B\ge(1-C_A/\ell)q\) by R161b (8), since \(\ell^6\le\sqrt\beta\). The linearized output has the form
\[
              X_0=\sqrt\beta\, J C_B y,\qquad
      \operatorname{rank}J\le3,\qquad \|J\|\le C_0\ell^{-2}.
\]
Here J weights the appropriate face components, including the incidence signs for the chosen orientations. A change of starting corner leaves the signed linear sum unchanged.

To bound the remainder, expand the four quaternion factors on each face in the tree gauge. For each selected face the imaginary error is at most \(Cu\) times the sum of the incident chord lengths. This follows from the quadratic Taylor remainder and bounded local multiplicity. Its array norm is at most \(Cu|y|\). Conjugation of the exact imaginary vectors by the measured paths changes this array by at most \(C\ell u\sqrt{S_B}\), since each path product is within \(C_0\ell u\) of one, and the original vector array has norm at most \(\sqrt{2S_B}\). Hence
\[
 \begin{split}
    |X-X_0|&\le C\sqrt\beta\,\ell^{-2}
                     (u|y|+\ell u\sqrt{S_B})\\
            &\le C_A\ell^5/\sqrt\beta\le C_A/\ell .                \tag{4}
 \end{split}
\]
This calculation is in the fixed tree gauge. It uses the weight's counting second norm before bounding the face array.

Now use \(|X|^2\le2|X_0|^2+2|X-X_0|^2\). The last term costs \(O(\ell^2)\) in the exponent. Bound the Haar density by its value at zero and extend the linear integral to the whole tangent space. In the coordinates \(\xi=\sqrt\beta\,Q_B^{1/2}y\), its precision matrix is
\[
       (1-C_A/\ell)I-4c\ell^4 K^*K,\qquad
                        K=J C_B Q_B^{-1/2}.
\]
The last product in K after J is an isometry. Thus \(\ell^4\|K\|^2\le C_0^2\). Reduce c if necessary. For large \(\ell\) at most three precision eigenvalues change from \(1-C_A/\ell\), and all remain above \(1/2\). The determinant in the Gaussian ratio costs \(O(1+d_B/\ell)\) in its logarithm, which is \(O(\ell^3)\). This proves (3).

### 2. Disseminate in a fraction of the volume

Let \(N_i\) be the four periods and \(W=\prod_i N_i\). In each axis choose the largest power of two \(n_i\) such that \(n_i\ell\le N_i/2\). Then \(n_i\ell>N_i/4\). Place the cube in the first slot with sites \(0,\dots,\ell-1\) in every axis. All its reads including full link endpoints have coordinates between 1 and \(\ell-2\).

Use the site reflection inequality of GLUE6ja (3) with the current product F on one side and 1 on the other. It gives \((EF)^2\le E[F\,\theta F]\). Start with \(F=\exp(c\ell^4|X|^2)\), which is bounded at every finite cutoff. Double the occupied slots successively across the planes at \(\ell,2\ell,\ldots,n_i\ell/2\) in axis i, one axis at a time. At every step the occupied slab lies in one closed half, with the opposite seam at distance \(N_i/2\) from the chosen plane. Reflection in a site plane at \(a\ell\) maps reads strictly between two consecutive multiples of \(\ell\) to reads strictly between two such multiples. A reflected endpoint may reach offset \(\ell-1\) in its new slot but never crosses the next seam. Both endpoints and all path links remain internal. Thus, with \(n=\prod_i n_i>W/(4\ell)^4\),
\[
        (E e^{c\ell^4|X|^2})^n
                  \le E\prod_{B\ {\rm occupied}}e^{c\ell^4|X_B|^2}.
                                                                    \tag{5}
\]
The local proof of (3) uses only that the paths and faces stay in their box. It applies to all the reflected insertions, including altered orientations and starting corners. No independence of the boxes is asserted.

### 3. Compare against the unchanged denominator

Split the remaining site interval in each axis into intervals of lengths between \(\ell\) and \(2\ell\), possible since the remaining length is at least \(N_i/2\). Take the full product partition. All \(n\) occupied boxes are original \(\ell\)-cubes. The other boxes have the aspect range of R161b. Following its §3, write \(D_*\) for the number of crossing links and \(J_*\) for the number of patches of crossing links, one patch per interface and transverse product of site intervals. They satisfy \(D_*\le CW/\ell,\ J_*\le CW/\ell^4\).

In the numerator of (5) the extra weights depend only on internal links in the respective boxes. Keep one crossing square per edge of a spanning tree on each transverse patch and drop other external action costs. Integrating from the leaves gives \(j(\beta)^{D_*-J_*}\) exactly, independent of the internal fields, with \(j(\beta)\asymp\beta^{-3/2}\) the single Haar integral. Apply (3) and R161b (7) in the boxes. For the ordinary denominator restrict the boundary chords and translated crossing links as in R161b §3. The boundary tree stays in the boundary, so external squares have price \(O(1/\beta)\) there. This gives
\[
 \begin{split}
 \log Z_{\rm inserted}&\le
       \sum_B\log G_B(\beta)-\tfrac32(D_*-J_*)\log\beta+CW/\ell,\\
 \log Z_{\rm ordinary}&\ge
       \sum_B\log G_B(\beta)-\tfrac32D_*\log\beta-CW/\ell .
 \end{split}                                                       \tag{6}
\]
Use the **same** partition and pressure trees in both sums. The only additional seam term \(J_*\log\beta\) is \(O(W/\ell)\) because \(\ell\ge c_0\sqrt M\). Divide the log ratio by n in (5). This proves the exponential estimate in (1).

Finally \(\Pr(|X|^2>C'/\ell+t)\le e^{-c\ell^4 t}\) for nonnegative t with \(C'\) sufficiently large. Integrating gives \(E|X|^4\le C/\ell^2\). The same argument gives \(O_k(\ell^{-1/2})\) in every fixed finite moment.

## Not done / not checked

**GAP:** The local weight and paths are deterministic. A posterior choice among many tests can increase the pressure. The result applies to an unselected Wilson law and gives no bound uniform over external pins. The surface loss in (6) is much larger than the order-one logarithm of the linear Gaussian tilt alone. There is no physical-width mixing or mass-gap conclusion.

## Resume here

Use (1) on the smooth remainder of a single-face Hodge decomposition. Pay the change to the true patch frames before conditioning on the distant links. Then integrate by parts on both perpendicular colors using linear residuals.
