# YM-SEED26. An information bound for a complete Wilson skin after any raw prefix

## Result

Fix the earlier skin R and input skin J. Take a complete raw output skin K farther inward than J by at least \(\rho s\) steps, for fixed \(\rho>0\). Keep any prescribed subset Z of its raw links, including their values. Write \(q_{u,Z}\) for the law of **all** remaining links of K given \(J=u\), the earlier history and Z. In the geometry of SEED19 there is one probability \(Q_Z\), independent of u, such that for sufficiently large \(\beta\) and \(s\ge4\beta\),
\[
 \boxed{\displaystyle
 \sup_{u,Z} D_{\rm KL}(q_{u,Z}\Vert Q_Z)
    \le C_\rho s^3 \left(\frac{\log M}{M}+(\beta/s)^{1/6}\right),
                     \qquad M=\lfloor\beta^{1/90}\rfloor .}          \tag{1}
\]
The supremum includes every subset and its values. The reference can depend on both and on the geometry. The same bound holds for mutual information under **any** input probability at this history, including the force-biased one. All logs are natural.

Average over a **second** complete skin between J and K. The terminal prefix stays fixed during the average. Compare each intermediate law to a reference on all its raw links. Pushing these references through the conditional law on the K side and mixing them gives \(Q_Z\). No single intermediate skin has to be good for all inputs.

At \(\beta\to\infty,\ \beta=o(s)\) the right side is \(o(s^3)\). Its absolute size is far too large to ensure the force loss required in SEED19.

## Labels

**Conjectured** pending independent review. **Source-claims** for SEED25b and SEED10, including the pointwise R161b (1) bulk bound. The PI suggested the suffix entropy test. Same-family collaborators checked the geometry and the transfer of the pinned action estimate and suggested the radial chord variable. Paper only.

**Notation in SEED25.** The brackets on the right of (1) there mean integration. Put \(D_e^{\rm loc}=\sum_j(b_{je}+a_j\mu_{je})\). Every \(D_e\) in its (3), the deterministic minimization, and (6) means \([D_e^{\rm loc}]\). The values of previously chosen links are integrated before comparing positions. No selection uses realized values.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in R161b-joint-heat SEED6-signed SEED10-decrement SEED19-field \
    SEED20b-swaps SEED22-information SEED25-cap SEED25b-probes
do
    git show d566ea3cb:"$N/YM-$f.md" | grep -n '^###'
done
~~~

### 1. Holding the suffix law fixed

Use the \(4s,8s,8s,8s\) torus with W sites and probability proportional to \(\exp(-\beta\mathcal A)\) against product probability Haar. The action is \(\mathcal A=\sum_f c_f,\ c_f=1-\operatorname{Re}U_f\) in quaternion coordinates, counting faces once. A skin \(\partial_i\) reads all positive links anchored on the vertex boundary of \([-i,s-1+i]^4\). Use nested skins of side lengths between s and \(3s\), in order R, J, K from outside in. K may be the raw endpoint S, the full X before compression or an earlier complete separator as in SEED25b (11).

Given R the outer \(\mathcal D=(t,B_Y,C,\sqrt t\,U+G)\) has no further effect on the interior. Fix \(P=(R,J=u,Z)\), at most \(O(s^3)\) raw pins. Use the ordinary Wilson law conditional on P, denoted by \(\mathbb P_P\). All raw values are allowed by the positive integral formula. Let T range over the complete skins in the middle third from J to K. There are at least \(c_\rho s\) of them. Write \(\mu_{P,T}\) for the marginal on T.

There is a common probability kernel \(L_{T,Z}\) from T to the raw suffix on K, independent of R and u. At fixed T no plaquette contains both a strictly interior and a strictly exterior anchor, since its anchors differ by at most one in every coordinate. Keep Z pinned on the interior side of the separated action. Thus \(q_{u,Z}=\mu_{P,T} L_{T,Z}\). With \({\rm av}_T\) denoting the uniform mean and references \(Q_T\) independent of P, put \(Q_Z={\rm av}_T Q_T L_{T,Z}\). Convexity and data processing give
\[
 D_{\rm KL}(q_{u,Z}\Vert Q_Z)
           \le {\rm av}_T D_{\rm KL}(\mu_{P,T}\Vert Q_T).           \tag{2}
\]
The output law on the left is identical for every T. This permits retaining the prefix without a change of measure in the average.

### 2. What the bulk estimate pays on selected faces

Write \(x_f=2\beta c_f,\ \xi=M^{-7/2}+\sqrt{\beta/s}\). For any subset F of elementary faces,
\[
                 \sum_{f\in F} E_P x_f\le\tfrac32 |F|+C W\xi .      \tag{3}
\]
Indeed SEED25b (2) gives \(\sum_f E_P x_f\le9W+C W\xi\) by the pressure secant. On each face outside F use its own radius M cube as in SEED25b §§1–3. If no pin touches that box and the exterior in its boundary tree is good, SEED25b (6)–(7) give the conditional lower bound \(3/2-C M^{-7/2}\), retaining the mean shift only by its nonnegativity. The number of unavailable boxes plus the sum of bad probabilities is at most \(C W(M^4/s+M^{-4})\). Subtract this lower estimate on the complement. The pins must be held fixed in this subtraction.

### 3. Patches, frames and a lower entropy bound

Use SEED10 §2 on each T, with patch side M. For clarity denote a patch by B. On each facet pack three-dimensional cubes of M vertices per side, with six-site gaps and six-site rim margins as there. Denote by \(r_T\) the cycle rank and by \(N_T\) the number of patches. In a patch use the vertical direction of SEED10, namely the last extrusion direction on the bottom facet, the fourth axis on the sides and axis 1 on the top. There are
\[
 a=2M(M-1)^2\ \text{vertical faces},\qquad b=(M-1)^2\ \text{bottom faces},\qquad p=a+b\ \text{chords}.
\]
Use moment matrices with all three colors, consistently orienting the faces. The rank count SEED10 (7) gives
\[
            N_T\le C s^3/M^3,\qquad
                   0\le r_T-aN_T\le C s^3/M .                      \tag{4}
\]
In the unmodified SEED6 §6 construction of T, every vertical square of each patch occurs among the fresh elementary squares. Transport its product to the lower patch corner along the patch tree consisting of a row and every column of the bottom grid, and all vertical lines. Use paths to the lower starting corners. They are available before the new upper horizontal edge is read. In particular the transported products together with the other fresh products are independent Haar **under reference Haar**, by successive changes of the new chord. Across T, every underlying fresh face used here has bounded multiplicity, since its minimal anchor lies on the skin, including the squares for final multiple inward attachments. The skins are disjoint in anchors.

For the entropy lower bound use a separate order. Use the narrow prism of SEED10 §3 for each patch, with transverse intervals \([-1,M]^3\), patch vertices \([0,M-1]^3\) at normal coordinate zero and normal interval \([-M,M]\). Free edges have a strictly interior endpoint. All faces touching them are internal. Its free-curl projection is onto the image of these edges extended by zero, with one copy per color. Write \(C_B\) for the compression to the a vertical faces and \(C_B^+\) for the compression to all p chosen faces, including the b bottom squares.

Put \(L_\beta=\tfrac32\log\beta+\log(2\pi^2)\). For entropy \(\mathfrak h_P\) against probability Haar, we claim
\[
 \begin{split}
 \mathfrak h_P(T)\ \ge\ &
    -r_T L_\beta+\tfrac{3aN_T}{2}\log(2\pi e)
           +\tfrac12\sum_B\log\det C_B - E_T,\\
                      &{\rm av}_T E_T\le C_\rho s^3(\log M)/M .
 \end{split}                                                       \tag{5}
\]

Here are details in the presence of the new pins. The initial connected tree is on the facet skeleton after deleting all patch vertices, with one pendant to each patch root. Leave the normal leaves until extending the graph later. The skeleton is connected by rerouting around each deleted cube on its one-site enlargement. Tree edges are Haar by gauge invariance off the pins. Expose full patches in succession, then extend by the remaining tree edges and complete the chords. At each patch condition further on the narrow prism exterior and the pendant. All previous readings are included. The gaps and margins separate the other patches, and all pins P miss the prism for \(M\ll \rho s\). The free part of its central section contains precisely this patch's vertices. Apply the single-link entropy lower bound \(-L_\beta-C\) to each of the final \(r_T-pN_T\) chords by mixing the six-face conditionals.

In the prism use the forest of SEED10 §3 including the pendant and patch tree. Given the exterior and pendant, the patch tree has independent Haar values by vertex gauge rotations. Condition also on the entire forest to lower-bound chord entropy. On good exteriors we get the lower bound for the p chords
\[
                  -p L_\beta+\tfrac{3p}{2}\log(2\pi e)
                         +\tfrac12\log\det C_B^+-C .               \tag{6}
\]
For the estimates here and below, call an exterior good if after fixing a boundary tree the maximum length of the scaled shortest boundary logs is at most \(M^6\). SEED25b (4)–(5) apply to these bounded aspect ratios, with paths of length \(O(M)\), \(O(M^4)\) faces and coordinates, and \(O(M^2)\) swaps per loop. In particular in nonforest log coordinates the normalized ratio to the Gaussian with the actual shift is \(1+O(M^{-8})\) on the central chart \(\max |z_e|\le M^{11}\). The tail is exponentially small under either density even after multiplying by any fixed polynomial in M and the coordinates. This follows from the same \(\exp(-cM^{18})\) tail and \(\exp(-C M^{16})\) normalization bounds.

For precision, the divergence to this Gaussian is \(O(M^{-8})\), bounding the upper log ratio in the tail by the quadratic action plus the log normalizer ratio since the Jacobian is at most one. The same upper bound holds on passing to the p chord coordinates. Their shifted Gaussian squared Mahalanobis length is bounded by twice the full quadratic action by minimization. Its mean under the actual law is therefore at least \(3p-O(p M^{-8})\), using the central ratio and the Gaussian tail. The expected negative log of the Haar chart Jacobian for the chords is \(O(M^{-8})\) by Taylor on the central set and \(-x\log x\le1/e\) on each Jacobian factor in the tail density. Transforming back adds \(-pL_\beta\) and the expected log Jacobian. Finally the transformation from the p linear chords to the p linear curls in the patch tree has determinant of absolute value one by bottom rows and successive heights. These facts prove (6) as in SEED10 (10). On bad exteriors use \(-p(L_\beta+C)\) by the single-link bound, losing at most \(C p\) relative to (6) since \(C_B^+\preceq I\).

The bad probabilities summed over all prisms on all T are bounded by \(C W M^{-7}\). Indeed a bad exterior forces \(\beta\mathcal A_{\rm prism}\ge c M^8\) by the boundary loop estimate. Each face belongs to \(O(M)\) prisms over the different layers, since the transverse spacing is at least M and only \(O(M)\) layers in a given orientation are close enough. Use (3). This proof also works when every prism is enlarged by a fixed factor, keeping P off all boxes. Thus the mean bad-prism loss in entropy is at most \(C_\rho s^3 M^{-4}\).

Finally SEED10 (17) and the following Schur complement argument give
\[
              \log\det C_B^+\ge\log\det C_B-3b\log(16M).
\]
Indeed the linear change replacing each bottom face by its normalized vertical average scales the determinant of the change by \(M^{3b/2}\). The transformed Schur complement dominates the two-dimensional base curl Gram matrix divided by 16 in each color, by testing horizontal edge fields constant along the vertical columns. Its unscaled Gram determinant is a positive integer. Combining with (4) and (6) proves (5).

### 4. A second moment comparison with room outside the patch

For the reference use a **wider** vertex box centered at each patch, of radius \(4M\) about one central vertex. Use its own deterministic boundary and interior trees, with the patch tree included in the forest. One path can join the patch root to the boundary in a normal direction. Complete by shortest paths to the forest or boundary. This calculation of an unconditional moment under P does not condition on any earlier patch on T. Thus overlaps with those patches, even across facets, are harmless. P still misses every box.

Denote the wide-box free-curl compression on the same vertical faces by \(D_B\). Extension by zero and the diagonal estimate in SEED10 (13) give
\[
 0\prec C_B\preceq D_B\preceq I,\qquad
                  (D_B)_{ii}\ge1/2-C M^{-7/2}.                    \tag{7}
\]
In each product \(w=\cos\theta+\mathbf n\sin\theta\) transported to the patch root, use
\[
        X(w)=2\sqrt\beta\sin(\theta/2)\mathbf n,\qquad
                       |X(w)|^2=2\beta c(w).
\]
The null chart endpoints can be assigned arbitrarily with the indicated lengths. In these coordinates Haar measure is
\(e^{-L_\beta}\sqrt{1-|X|^2/(4\beta)}\,d^3X\)
on the ball of radius \(2\sqrt\beta\), by radial substitution. Let \(X_B\) concatenate the a vectors, and set \(A_B=E_P X_B X_B^\top\), without subtracting the mean.

For some \(\delta_B\ge0\),
\[
 \begin{split}
 S_B&= A_B-D_B+\delta_B I\succeq0,\\
 {\rm av}_T\sum_B 3a\delta_B&\le C_\rho s^3 M^{-4},\\
 {\rm av}_T\sum_B\operatorname{tr} S_B&\le C_\rho s^3 \xi .
 \end{split}                                                       \tag{8}
\]
To verify the first two lines, fix the wide exterior and forest. On the good event of §3, the transported vertical products have a common root rotation in the original frame. In the central chart each scaled radial vector differs from its linear curl by \(O(M^{22}/\sqrt\beta)\) by Taylor expansion of the four factors. The connecting paths have been set to one. The squared error for a unit linear combination of the array is \(O(M^{47}/\beta)\). Use \((x+y)^2\ge(1-M^{-8})x^2-M^8 y^2\), the central density ratio and the tail bound in §3. The linear uncentered second moment dominates the covariance \(D_B\), unchanged by the common rotation because of the three identical color copies. This proves the lower matrix bound with \(\delta_B=C M^{-8}+\Pr_P(\text{wide exterior bad})\) by discarding the bad contribution. Sum with the enlarged-prism count in §3.

For the last line, the traces of \(A_B\) sum **exactly** to the expected sum of the \(x_f\) of the selected vertical squares. These faces are distinct across T. Use (3) on their union, subtract the diagonal lower bound in (7), and add the correction just estimated. The term \(C W\xi\) is paid once and divided by the number of layers, giving (8). The radial change avoids requiring a pinned estimate on fourth moments of face angles.

### 5. A common density and an entropy comparison

Take \(0<\eta\le1\), and \(\Sigma_B=D_B+\eta I\). Relative to product Haar on the raw T links, form a density by multiplying

* for each patch, \(e^{a L_\beta}\) times the centered Euclidean Gaussian density with covariance \(\Sigma_B\) evaluated at \(X_B\),
* for every remaining fresh square, \(e^{-\beta c_f}/J(\beta)\), with \(J(\beta)=\int e^{-\beta c(w)}dw\).

The integral is positive and at most one by the reference independence in §3 and the radial Jacobian in §4. Normalize to get \(Q_T\). This increases the density, so the negative log before normalization is an upper bound on the negative log after. Also \(\log J(\beta)\le-L_\beta+C\) by radial integration. Each remaining square costs at most \(-L_\beta+C+E_P x_f/2\) in cross entropy. By (3) on their union and (4), their mean cost **in addition to** the \(-L_\beta\) terms is bounded by \(C_\rho s^3(1/M+\xi)\).

Each patch's cross entropy contribution is
\[
 -aL_\beta+\tfrac{3a}{2}\log(2\pi)+\tfrac12\log\det\Sigma_B
                +\tfrac12\operatorname{tr}(\Sigma_B^{-1}A_B).
\]
The trace is at most \(3a+\eta^{-1}\operatorname{tr}S_B\). Subtracting the entropy lower bound (5) cancels every \(-L_\beta\) term as well as the Gaussian constants. Therefore
\[
 {\rm av}_T D_{\rm KL}(\mu_{P,T}\Vert Q_T)
 \le C_\rho s^3\left(\frac{\log M}{M}+\frac{\xi}{\eta}\right)
       +\tfrac12 {\rm av}_T\sum_B\log\frac{\det\Sigma_B}{\det C_B}.  \tag{9}
\]

Here is the determinant estimate with the two box sizes kept distinct. For a vertical string of \(M-1\) squares above one horizontal edge let \(T_0=\operatorname{tridiag}(-1,2,-1)\), and use \(T_*\) for the direct sum over strings and colors. As in SEED10 §5, \(C_B\succeq T_*/16\) by the curl norm bound and the free horizontal columns in the narrow prism. The matrix \(D_B-C_B\) is positive semidefinite. Its diagonal is bounded by \(C l^{-7/2}\) for l one plus the distance to the patch rim, since \(D_B\) is also dominated by the infinite curl projection. Thus SEED10 (16) gives
\[
                    \log\det D_B-\log\det C_B\le C M^2 .          \tag{10}
\]
For clarity, the comparison takes \(S=D_B-C_B\), bounds the determinant ratio by \(\det(I+16T_*^{-1/2}S T_*^{-1/2})\) and uses the product over principal string blocks. At horizontal depth t split each string into vertical depths \(k<t\) and \(k\ge t\). The positive matrix is at most twice its split diagonal blocks by Cauchy. The first part costs \(O(1)\) in log determinant by the trace bound and \((\sum_k \sqrt k\,k^{-7/4})^2<\infty\), since the inverse string diagonal is at most k. The second has trace before applying the inverse at most \(C M t^{-7/2}\). In the eigenbasis of \(T_0\) use Hadamard and
\(\log(1+x/\lambda)\le x/\tau+[\log(\tau/\lambda)]_+\)
at \(\tau=t^{-7/3}\). There are at most \(C M\sqrt y\) eigenvalues below y by the sine formula for \(T_0\), so the second part costs \(C M t^{-7/6}\). There are \(O(M)\) strings at each t. This proves (10).

For the added \(\eta I\), \(D_B\succeq T_*/16\) bounds the further log determinant increase by \(C M^3\sqrt\eta\). Indeed on each string
\[
 \sum_i\log(1+16\eta/\lambda_i)
 \le \int_0^\infty C M\sqrt y\,\frac{16\eta}{y(y+16\eta)}\,dy
 \le C' M\sqrt\eta .
\]
In (9) use (4) and take \(\eta=\xi^{2/3}\), at most one for sufficiently large \(\beta\) in the stated range. Since \(\xi^{1/3}\le M^{-7/6}+(\beta/s)^{1/6}\), (2) proves (1).

### 6. The actual prefix, its force tilt and the missing size

Keep \(\mathcal E=(\mathcal D,R)\), the bracket \([f]=\tfrac12\int E[\sigma^2 f]\,dt\) and \(H=E[v_0(K^--E[K^-\mid R])\mid\mathcal E,J]\) of SEED20b (1). The \(K^-\) here is the earlier inward force. Use
\[
 V=[|H|^2],\quad P_Z=[|E[H\mid\mathcal E,Z]|^2],\quad
 A_Z=H-E[H\mid\mathcal E,Z],\quad
 a_Z=E[|A_Z|^2\mid\mathcal E,Z].
\]
Then \([a_Z]=V-P_Z\). At each fixed history \((\mathcal E,Z)\), any input probability \(\lambda\) on J gives the information
\[
 I_\lambda=\int D_{\rm KL}(q_{u,Z}\Vert Q_Z)\,d\lambda(u)
       -D_{\rm KL}\left(\int q_{u,Z}\,d\lambda(u)\,\middle\Vert\,Q_Z\right)
               \le B_s,\qquad
 B_s=C_\rho s^3\left((\log M)/M+(\beta/s)^{1/6}\right).
\]
This follows by the entropy chain rule. On \(a_Z>0\) take \(\lambda\) with density
\((a_Z+|A_Z|^2)/(2a_Z)\) relative to the **actual posterior of J given the history**. By the block version of SEED22 (2)–(3), the conditional prediction cost is at most \(4a_Z I_\lambda\). Indeed conditional on the two inputs the squared assignment contrast has expectation at most twice the Jensen–Shannon divergence of the swapped output product laws, hence at most four times that of the two suffix laws. The tilted pair has both marginals \(\lambda\), so the latter divergence averages to at most \(I_\lambda\). Use conditional Cauchy as in SEED25b (9). Zero variance contributes zero. Integration gives
\[
 \begin{split}
 [\,|E[A_Z\mid\mathcal E,K]|^2\,]
 &\le 4[a_Z I_\lambda]\\
 &\le 2[(a_Z+|A_Z|^2)D_{\rm KL}(q_{J,Z}\Vert Q_Z)]\\
 &\le 4B_s(V-P_Z).                                                 \tag{11}
 \end{split}
\]
In particular no interchange of the tilted law with the intermediate-layer average has been made. For the first k squares Z chosen with K in SEED25b (10), the distance from J is still proportional to s. One can use \(P_Z\le C k\epsilon V\) from that result. For a later S project down through K as in SEED25b (11), and at the last step through X to the issued reading. Combining with the trivial variance bound,
\[
       B_{h,l}\le P_Z+
           \min\{V-P_Z,\ 4[a_Z I_\lambda]\}
       \le P_Z+\min(1,4 B_s)(V-P_Z).                               \tag{12}
\]
Here \(B_{h,l}\) denotes the original terminal prediction cost in SEED20b (1), using the prescribed label after projection. If \(P_Z<W_h/7\) and \(P_Z<V\), the entropy route through this separator would suffice at the given step if
\[
          \frac{[a_Z I_\lambda]}{V-P_Z}
                       \le\frac{W_h/7-P_Z}{4(V-P_Z)} .              \tag{13}
\]
For \(P_Z=V\) the suffix costs zero and one tests \(P_Z\) directly. Equation (1) bounds the left side of (13) by a quantity that can grow almost like the surface count. Even if \(V/W_h\) stays of constant order, the bound in (12) from (1) alone reduces to V at large s.

### 7. A control for the remaining inference

Let J be a fair sign and let n output signs have conditional density
\(1+\alpha J\prod_i z_i\) against product fair signs, \(0<\alpha<1\). Put \(H=J\) and keep no other history. Every proper subset is independent of J. For **every** proper prefix, conditional on its values, the remaining signs have divergence to their product fair law
\[
              \tfrac12\{(1+\alpha)\log(1+\alpha)
                          +(1-\alpha)\log(1-\alpha)\}\le\log 2
\]
for either input, by parity balance. This also bounds the channel capacity at that prefix, and the empty suffix costs zero. But the full prediction is \(\alpha\prod_i z_i\), with squared cost \(\alpha^2 V\). Thus even bounded information radii for all prefixes, plus vanishing prediction on all proper subsets, allow a surviving order-one fraction arbitrarily close to one. This example tests a general information implication only. It has no asserted Wilson realization.

## Not done / not checked

**GAP:** The signed losses and physical infrared information in (13) are uncontrolled. The incoming \(V/W_h\) is a separate input. The summed positive excess in SEED19 (20) requires all the relevant widths. Here the distance is proportional to s. The result applies at \(s=\lceil L_{\rm phys}/a_{\rm mesh}\rceil\) under its stated scale conditions, with the same issued family, cutoff first at fixed outer index and then the prescribed outer returns. It does not address the remaining masks or establish a continuum mass gap.

## Resume here

Subtract the divergence of the output mixture to the common reference before bounding a conditional response. The large local costs in §5 may be present even for identical channels. A useful cancellation must retain the dependence of the mixture on the prefix and distinguish the parity control.
