# YM-SEED25b. Prediction of fresh Wilson plaquettes in a thick annulus

## Result

A surface number of arbitrary link pins leaves a uniformly small **volume mean** squared Hellinger error for the law of a single elementary plaquette. The reference is the exponential of a centered isotropic Gaussian with variance \(1/(2\beta)\) per component. The proof charges the actual shift of the field in a box to the excess in a bulk action bound. It uses only a first moment of the pinned action.

On a Wilson annulus of thickness proportional to s this gives two estimates with the actual incoming force of SEED20b, allowing arbitrary concentration. Write
\[
            \epsilon=\beta^{-7/180}+\sqrt{\beta/s}.
\]
Use \(\beta\) sufficiently large and \(s\ge 4\beta\). Constants may depend on the fixed lower bound on the relative annulus thickness and the fixed surface count multipliers below.

* There is a complete intermediate skin and a first block of k disjoint squares on that skin whose **joint** prediction of H has squared cost at most \(C k\epsilon V\). One may take k growing with \(k\epsilon\to0\) when \(\beta\to\infty,\ \beta=o(s)\). All remaining readings of this skin are unpaid.
* For an ordered list of \(N\asymp s^3\) disjoint probe squares chosen across the annulus, every input row has mean normalized squared exchange at most \(C\epsilon+C\log(2m)/N\). Here m is the number of input links. The same list can give a bound \(C\epsilon V\) on the sum of the weighted squared entries **at each probe**. These probes can precede a full endpoint. They need not form a separating set.

The first assertion is about the beginning of a legal separating list. The second has more positions and controls the individual normalized rows in mean. Neither gives the necessary sum or operator estimate for a full separator.

## Labels

**Conjectured** pending independent review. **Source-claims** for R161b (1), the box arguments of SEED10, and the earlier force, projection and exchange identities. Same-family collaborators contributed the volume choice, conditional normalization and simultaneous row selection. Paper only.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in R161b-joint-heat SEED10-decrement SEED19-field SEED20b-swaps \
    SEED22-information SEED23b-modes SEED25-cap
do
    git show d273777be:"$N/YM-$f.md" | grep -n '^###'
done
~~~

### 1. A bound uniform over all the pins

Use the ordinary periodic SU(2) Wilson law on periods \(4s,8s,8s,8s\), \(W=8(4s)^4\) sites, \(6W\) faces. Use probability Haar on positive links and action
\(\mathcal A=\sum_f c_f\), \(c_f=1-\operatorname{Re}U_f\)
in quaternion coordinates. Fix any set P of at most \(C_0 s^3\) raw links at arbitrary values, using the positive conditional density on all other links. Write \(E_P\) for its expectation at coupling \(\beta\). Set
\[
 M=\lfloor\beta^{1/90}\rfloor,\qquad
 Q_\beta=\mathcal L(\exp(X/\sqrt\beta)),\qquad
                      X\sim N(0,I_3/2).
\]
Take \(h^2(p,q)=\int(\sqrt{dp}-\sqrt{dq})^2\), in the range \([0,2]\).

For each elementary face f use the vertex box of radius M about its minimal corner. Call f available if no pin touches a vertex of the box. Let \(O_f\) contain all links except those with a strictly interior endpoint, and additionally the values of a fixed interior forest specified in §2. On available faces let
\[
       b_f=E_P h^2(\mathcal L_P(U_f\mid O_f),Q_\beta).
\]
Choose the base vertex and orientation of f in advance. On unavailable faces set \(b_f=2\). We claim
\[
             \frac1{6W}\sum_f b_f
                      \le C(M^{-7/2}+\sqrt{\beta/s}).               \tag{1}
\]
The count of unavailable faces is at most \(C M^4 s^3\). The larger conditioning \(O_f\) permits using (1) also when the other observed plaquettes avoid this box, by convexity of squared Hellinger distance in its first argument.

First compare pinned and unpinned log partition functions \(F_P(v)\) and \(F(v)\), including the constant action of wholly fixed faces and dividing by W. Since each pin meets six faces, varying all pinned links costs at most \(12v|P|\) in the exponent. Thus
\[
 |F_P(v)-F(v)|\le 12v|P|/W .
\]
Let \(\alpha=\sqrt{\beta/s}\le1/2\). By convexity,
\[
 \frac{\beta}{W}E_P\mathcal A
 \le \frac{F((1-\alpha)\beta)-F(\beta)}{\alpha}
                  + C\frac{\beta}{s\alpha}
 \le \frac92+C(\sqrt{\beta/s}+\beta^{-1/12}).                     \tag{2}
\]
The backward secant at \(\beta\) bounds \(-\beta F_P'(\beta)\) from above. In the last step integrate the pointwise unpinned R161b (1) with \(T=\beta/2,\ b=4s\) and use \(-\log(1-\alpha)/\alpha=1+O(\alpha)\). Consequently the face average of \(E_P 2\beta c_f\) is at most \(3/2+C(\sqrt{\beta/s}+\beta^{-1/12})\). This comparison does not require translation invariance under the pins.

### 2. The local conditional with its actual mean

Fix an available f. Every face meeting a link with a strictly interior endpoint is inside the box. Gauge the boundary edges along a tree of paths of length \(O(M)\) to a boundary root. This uses only the exterior. Each remaining boundary edge closes a path of length \(O(M)\). Sorting steps by coordinates and canceling reverse steps expresses its angle bound as a sum of \(O(M^2)\) face angles in the box, preserving the order of steps in each individual coordinate. In particular the scaled shortest log w on every boundary edge obeys
\[
          |w|\le C M^2\sqrt{\beta\mathcal A_f},
\]
where \(\mathcal A_f\) is the total action in this box, by \(1-\cos\theta\ge2\theta^2/\pi^2\) and the maximum face cost. Good means all such scaled lengths are at most \(M^6\). This event is exterior measurable, although its upper cost can use the whole box. Averaging with weight \(1/(6W)\) and counting each face in \(O(M^4)\) boxes gives
\[
 \frac1{6W}\sum_{f\ {\rm available}}\Pr_P(\text{bad at }f)
       \le \frac{C}{M^8}\frac1{6W}\sum_f E_P\beta\mathcal A_f
       \le C M^{-4}.                                                \tag{3}
\]

Fix a deterministic interior forest, chosen by geometry alone, rooted on the boundary, with one parent per interior vertex. Include three sides of f in a path, leaving the fourth out. For example first join this path by a simple shortest path from one of its vertices to the boundary avoiding the other path vertices. Such a path can run along a direction perpendicular to f. Complete by shortest paths to the assigned set or the boundary. The resulting depth is \(O(M)\). At fixed forest values use the interior site frames to set those edges to one. The boundary remains in its chosen frame. Each free nonforest link transforms by fixed left and right multiplications, preserving Haar. In this frame the plaquette is exactly one of those links or its inverse. Restoring it to the original frame adds a conjugation fixed by \(O_f\).

For (4)–(7) and the entire chart comparison assume good exterior data. Here are the details at the chosen powers. As in SEED10 §3 write z for the scaled shortest logs of the free nonforest edges in this frame. Use
\[
             q(z)=\tfrac12\|D_T z+d_\partial w\|^2
\]
with the scalar edge-to-face curl on the nonforest and boundary columns, acting independently on three colors. For the true chart and the linear model respectively,
\[
 \max|z_e|\le C(M^2\sqrt{\beta\mathcal A_f}+M^7),\qquad
 \max|z_e|\le C(M^2\sqrt{q(z)}+M^7).                               \tag{4}
\]
Close each edge by its two forest paths and a boundary path of length \(O(M)\), sort the resulting loop as above and pay the boundary path by the good bound. In the linear case use the additive identity. With zero boundary the last term drops, proving injectivity and the lower quadratic estimate \(q(z)\ge c\|z\|^2/M^8\) in that case.

Let G have density proportional to \(e^{-q(z)}\) against Euclidean volume. The true density in the chart is proportional to
\(e^{-\beta\mathcal A_f}\prod_e\operatorname{sinc}^2(|z_e|/\sqrt\beta)\),
zero outside. The common Haar factors are removed. On \(\max|z_e|\le M^{11}\), Taylor expansion with bounded cubic remainder per face gives
\[
 |\beta\mathcal A_f-q|\le C M^{37}/\sqrt\beta\le C M^{-8},\qquad
 \left|\sum_e\log\operatorname{sinc}^2(|z_e|/\sqrt\beta)\right|
                      \le C M^{26}/\beta .                          \tag{5}
\]
All boundary coordinates obey the same cutoff. On the complementary region (4) bounds each unnormalized density by
\(\exp(-cM^{18})\exp(-c\|z\|^2/M^8)\).
Each normalization is at least \(\exp(-C M^{16})\) by integrating over a fixed small coordinate cube, since there are \(O(M^4)\) faces and \(O(M^4)\) coordinates. The tail integrals even with \(1+\|z\|^2\) cost at most a factor \(\exp(C M^4\log M)\) beyond \(\exp(-cM^{18})\). Hence on the central set the normalized density ratio to G is \(1+O(M^{-8})\). In particular total variation is at most \(C M^{-8}\).

The Gaussian curl on f has law \(N(\mu_f,\gamma_M I_3)\) in the chosen frame. Its covariance per color is the diagonal of the orthogonal projection onto the range of the free curl, since subtracting a gradient vanishing on the boundary sets arbitrary forest entries to zero. By the first inequality of SEED10 (13),
\[
                     0\le1/2-\gamma_M\le C M^{-7/2}.              \tag{6}
\]
For this cube the argument there uses a supported approximation inside distance \(M/3\) of the central face. Equivalently, a smaller centered prism of the shape there fits inside this cube with transverse margin proportional to M. Extending its free edges by zero gives a subspace of the box curl range and hence the same lower bound. All cube free curls extend by zero to the infinite lattice, where the diagonal is \(1/2\).

In the linear model the oriented face is precisely the signed distinguished chord. On the central set its actual \(2\beta c_f\) is at least \(1-C M^{22}/\beta\) times the squared length of that coordinate. Therefore on good pins
\[
 \begin{split}
 E_P[2\beta c_f\mid O_f]
   &\ge (1-C M^{-8})(3\gamma_M+|\mu_f|^2)- C M^{-8},\\
 h^2(\mathcal L_P(U_f\mid O_f),Q_\beta)
   &\le C(M^{-8}+M^{-7}+|\mu_f|^2).
 \end{split}                                                       \tag{7}
\]
For the second line use \(h^2\le2\,{\rm TV}\) on the chart comparison, push forward by the same exponential and frame, then use the triangle inequality for h. The Gaussian divergence to \(N(0,I_3/2)\) is \(|\mu_f|^2+\tfrac32(2\gamma_M-1-\log(2\gamma_M))\), an upper bound on squared Hellinger distance. Restoring the frame leaves the reference invariant.

### 3. Paying for the shift

Average the **first** inequality of (7) on the available good events and discard the other nonnegative action contributions. Their missing fraction in the constant Gaussian term costs at most \(C(M^{-4}+M^4/s)\) by (3) and the pin count. Use (2) and (6) to get
\[
 \frac1{6W}\sum_{f\ {\rm available}}
        E_P[1_{\rm good}|\mu_f|^2]
    \le C\big(M^{-7/2}+\sqrt{\beta/s}+\beta^{-1/12}
                                   +M^{-4}+M^4/s\big).              \tag{8}
\]
In this range \(s\ge4\beta\ge4 M^{90}\). The second line of (7), the trivial bound two on other events and (8) prove (1). The average may be restricted to any deterministic bank of at least \(c_* W\) faces by increasing the constant by \(1/c_*\). In particular (1) allows the pinned values to be chosen adversely before averaging over the bank. It does not allow new pin values for each candidate face.

### 4. Exchange at the actual force weight

Keep \(H,V,[\,\cdot\,],\mathcal E,R,J,S\) as in SEED25 §1. H is known at \((\mathcal E,J)\) with \(E[H\mid\mathcal E]=0\). Its definition includes the same earlier \(v_0\), rounded labels and noisy observations. Allow a fresh output to be a block of plaquettes, and an input u to be either an individual \(u_j\) or all J at once. Let \(\mathcal C\) include \(\mathcal E\), earlier input readings and earlier outputs. For the conditional pair law \(\rho(du)q_u(dz)\) put
\[
 A(u)=E[H\mid\mathcal C,u]-E[H\mid\mathcal C],\qquad
 a=E[|A|^2\mid\mathcal C],\qquad a_{je}=[a].
\]
For \(a>0\) the tilt \(d\gamma=|A(u)-A(u')|^2\,d\rho(u)d\rho(u')/(2a)\) is a probability. For the two output laws set
\[
 P_1=q_u\otimes q_{u'},\qquad P_2=q_{u'}\otimes q_u,\qquad
 \Gamma=\frac12\int\frac{(dP_1-dP_2)^2}{dP_1+dP_2}.
\]
The SEED20b exchange entry is \(r_{je}^2=[a\int\Gamma\,d\gamma]/a_{je}\), with zero contributions for zero weights. The input factors cancel from the contrast and swapping the outputs gives the displayed symmetrization. The proof of SEED20b (9)–(10) applies to blocks. For any common reference Q,
\[
 \begin{split}
 E[|E[A\mid\mathcal C,z]|^2\mid\mathcal C]
    &\le a\int\Gamma\,d\gamma,\\
 \Gamma\le h^2(P_1,P_2)
    &\le 2h^2(q_u,q_{u'})
     \le4\{h^2(q_u,Q)+h^2(q_{u'},Q)\}.                              \tag{9}
 \end{split}
\]
The first line is conditional Cauchy on the two-copy identity. The second uses \((\sqrt x+\sqrt y)^2\le2(x+y)\), multiplication of affinities on products and the triangle inequality.

In the following constructions previous outputs are always pinned as raw edges. By separation at R, \(q_u\) uses the ordinary Wilson conditional with R, the previous outputs and the inputs through u fixed. At an unused square fix its base vertex. Site gauges at the other three vertices act transitively and freely on the three tree edges, preserve the based plaquette and fix the previous readings, the entire J and the exterior data. Thus the tree edges are independent Haar, also independent of H and the based plaquette given these histories. This holds jointly for vertex-disjoint fresh squares. The change of the last edge to the plaquette is then a known Haar isometry. So (9) applies directly to the products or after reading their trees. The common pins for comparing candidates omit each candidate's own tree. At a later probe all previously completed raw squares stay pinned.

### 5. A growing first block on a single intermediate skin

Take \(d\ge c_1 s\) for fixed \(c_1>0\). In the middle third of the intermediate skin indices between J and S use one positive facet and two fixed tangent directions. Take face anchors in a common three-dimensional tangential grid on this facet, for example all three coordinates from \(\lfloor s/4\rfloor\) through \(\lfloor3s/4\rfloor-2\). There are \(\asymp s\) layers and \(\asymp s^3\) positions per layer. Together they occupy at least a fixed fraction of the torus face count. All their radius M boxes miss R and J for large s.

Choose a layer uniformly, independently of the field. Partition each grid axis into intervals of length \(6M\), dropping the last remainder. In each product cell retain the central subcube of side M. Use the same partition in every layer. Select k distinct cells uniformly without replacement and an independent uniform anchor in each central subcube, for
\[
                          1\le k\le c_2(s/M)^3
\]
with \(c_2>0\) sufficiently small. The retained bank still has size at least \(c_* W\). In random order each selected position is marginally uniform on it. All k boxes are disjoint with a gap of more than two links.

At fixed raw pins P consisting of R and part or all of J, condition on the exterior of the selected boxes and their forests. The remaining integrals factor because no face touches free links from distinct boxes. Each kernel uses just its own boundary and forest, giving precisely the kernels used in (1). Convexity and subadditivity of squared Hellinger distance on products imply
\[
 h^2\!\left(\mathcal L_P((U_f)_{f\ {\rm chosen}}),Q_\beta^{\otimes k}\right)
                  \le \sum_{f\ {\rm chosen}} b_f .
\]
Averaging over the choice gives at most \(C k\epsilon\) by (1) uniformly over the pins. With input all J and \(\mathcal C=\mathcal E\), the force increment is H. Apply (9) before integrating \(\gamma\) and the bracket. Their weights are unchanged across the choices. For some deterministic layer and first block Z of raw square edges,
\[
                   [\,|E[H\mid\mathcal E,Z]|^2\,]
                              \le C k\epsilon V.                  \tag{10}
\]
The choice can use the ensemble and H as a function, never an observed configuration.

Complete this skin to a raw separator K with Z its first readings. By the Markov law and orthogonality,
\[
 \begin{split}
 Y_*=[|E[H\mid\mathcal E,S]|^2]
   &\le [|E[H\mid\mathcal E,K]|^2]\\
   &\le C k\epsilon V+
    [\,|E[H\mid\mathcal E,K]-E[H\mid\mathcal E,Z]|^2\,].            \tag{11}
 \end{split}
\]
This pays for all functions of Z, including cap-normalized polynomials. An almost uninformative observation can still change the conditional usefulness of later ones. The final cost in (11) is on the same skin under the same tilt.

### 6. Simultaneous normalized rows on many movable probes

Instead start with the grid of §5 across all its layers, taking every third site in all four coordinates. The candidate squares have disjoint vertices and there are at least \(c_*W\) of them. Choose \(N=\lfloor c_3 s^3\rfloor\) probes in succession for a fixed \(c_3>0\), using only unused candidates. The number remaining always exceeds a fixed fraction of W for large s. Use any fixed order of the m raw J links.

At a step with a fixed earlier list of positions, for each j the conditioning just before the fresh tree and the force increment are common across candidates. This remains true when the tree is inserted by §4. For fixed values of these pins and \(u,u'\) there are two pin assignments with \(O(s^3)\) links each. Apply (1) and (9) to both, averaging over the remaining candidates. An unavailable box is charged two in (1), even if the square itself is untouched. This gives a bound \(C\epsilon\) on the average of \(\Gamma\) **before** integrating the tilt. In particular, with \({\rm av}\) denoting this finite candidate mean,
\[
 {\rm av}\ r_{je}^2\le C\epsilon,\qquad
 {\rm av}\sum_j a_{je} r_{je}^2\le C\epsilon V .                   \tag{12}
\]
Division after averaging the numerator works because \(a_{je}\) is common for a given j and prior list. The second bound uses conditional orthogonality \(\sum_j a_{je}\le V\). Each \(r_{je}\) refers to the square's chord. The tree entries have zero exchange by independence. The direction, the centered cap and the full true Gram price each cost at most \(a_{je}r_{je}^2\) by (9) and projection.

For comparison also take the entire J as one input at this step. Write \(V_e=[|H-E[H\mid\mathcal E,Z_{<e}]|^2]\), where \(Z_{<e}\) is the earlier raw probe list. The same proof bounds the candidate mean of the next increase in squared prediction by \(C\epsilon V_e\). Here the input increment is the current residual and the increase is exactly its squared projection onto the next augmented history. Conditioning on earlier probes is essential.

Discard candidates exceeding four times either of the last two mean bounds (the weighted sum and the whole-input increase). At least half remain. On those the row means in (12) are at most \(2C\epsilon\). Maintain the positive sum
\[
             \Phi_e=\sum_{j=1}^m\exp\left(\sum_{i\le e}r_{ji}^2\right)
\]
indexed by probe steps. Choose a remaining candidate minimizing \(\Phi_e\) with deterministic ties. Since \(0\le r_{je}^2\le1\), convexity gives
\(\Phi_e\le(1+2(e_{\rm nat}-1)C\epsilon)\Phi_{e-1}\) by averaging, with \(e_{\rm nat}=\exp(1)\). Starting at m, we get for all \(1\le k\le N\) on the same deterministic list
\[
 \begin{split}
 \max_j\sum_{e\le k} r_{je}^2&\le\log m+C'k\epsilon,\\
 \sum_j a_{jk}r_{jk}^2&\le C' \epsilon V,\\
 [\,|E[H\mid\mathcal E,Z_{\le k}]|^2\,]
       &\le \{1-(1-\min(1,C'\epsilon))^k\}V .
 \end{split}                                                       \tag{13}
\]
The last line iterates the retained lower bound on the residual \(V_{k+1}\). No inference about a postselected random path is needed. This construction can use the actual time-integrated costs to select the order. It need not be computationally efficient.

## Not done / not checked

**GAP:** For a complete endpoint append S to the probe list if desired. This raises the predicted square and leaves an additional cost
\([|E[H\mid\mathcal E,Z_{\le N},S]-E[H\mid\mathcal E,Z_{\le N}]|^2]\).
No estimate here controls this cost, or the residual of (11), by the required fraction. At the terminal step compress X only after accounting for the raw costs. Small row means leave the matrix norm open, and the last line of (13) can approach V at a surface number of steps.

For \(s=\lceil L_{\rm phys}/a_{\rm mesh}\rceil\) these are finite estimates and give small errors in the stated ranges when \(\beta\to\infty,\ \beta=o(s)\). Verify these conditions on any proposed family. Keep the cutoff first at fixed issued outer index and then the prescribed outer returns. The incoming \(V/W_h\), the weighted excess in SEED19, the other masks and the continuum gap remain separate.

## Resume here

For an intermediate skin use one conditioning on J and examine the **joint** conditional entropy of many separated tangential patches. The common Gaussian shift estimate (8) is averaged over thickness. After committing to one layer, conditional comparisons for later readings cannot assume a fresh volume of choices on that layer.
