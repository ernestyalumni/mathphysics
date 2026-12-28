# YM-SEED70b. A growing cube of raw Wilson links

## Result

Keep the ordinary SU(2) field of SEED70 with \(M=\lfloor\beta^{1/12}\rfloor,\ s\ge M^2\), sides \(4s,8s,8s,8s\) and \(J=\min(s,\lfloor\beta^{1/3}\rfloor)\). Take every link internal to the vertex cube \([0,n]^4\) as X. For all sufficiently large coupling, with absolute constants,
\[
 \boxed{\displaystyle
   1\le n\le J^{1/4},\qquad C_0 n\le d\le s
    \quad\Longrightarrow\quad
   I(X;\mathcal H_d)\le C n^8(J^{-2}+d^{-8}) .}                    \tag{1}
\]
The exterior reads all positive links with anchors at periodic maximum distance at least d from zero. This proves vanishing for \(n=o(J^{1/4})\) and \(n/d\to0\). The estimate also applies to every subreading of this cube, including all positive links anchored in \([0,n-1]^4\).

Use all internal face components and project onto the space of open-box curls. This gives a uniformly conditioned comparison Gaussian. The other important estimate is a bound on the sum of squares of path variations over all cochains. It replaces a dimension factor in the derivative costs.

## Labels

**Conjectured** pending independent review. **Source-claims** for the SEED69 moment estimates and SEED70 argument. The PI independently considered polynomial estimates with the original triangular face minor and supplied the row and column counts for that inverse. The proof here changes coordinates before using the Gaussian inequalities. Paper only.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in SEED4-first-mask SEED51-prediction SEED54c-cosine SEED57b-pairs SEED60-rotation SEED60b-empirical SEED69-common-frame SEED70-raw-box
do
    git show a4e8a2602:"$N/YM-$f.md" | grep -n '^###'
done
~~~

### 1. The covariance on open curls

Write B for the vertex cube. Use scalar edge and face cochains internal to B. Let \(\mathcal C=\operatorname{im}d_{1,B}\) be the space of their additive curls. Choose a Euclidean isometry U from a coordinate space onto \(\mathcal C\) and extend its outputs by zero to the infinite lattice. For the infinite curl projection \(\Pi\) of SEED70,
\[
                     c I\le U^*\Pi U\le I .                        \tag{2}
\]

Here is the extension proof. Given \(u\in\mathcal C\), let a be its minimum norm primitive, \(d_{1,B}a=u\). Then \(d_{0,B}^*a=0\). Use forward differences \(D_j\) on the interval of vertices and the counting adjoints, acting on the appropriate tensor factors. Expanding the squares gives
\[
 \|d_{1,B}a\|^2+\|d_{0,B}^*a\|^2
           =\sum_i \|D_i^*a_i\|^2+\sum_{i\ne j}\|D_ja_i\|^2 .
\]
The cross terms cancel because adjoints in distinct coordinates commute with the differences on the other factor. In one dimension each value of an edge field is a signed partial sum of its adjoint difference. Thus \(\|a\|\le C n\|u\|\).

Reflect the vertex coordinates in the faces of B to fold \([-n,2n]^4\) onto B. Pull a back with the signs of the oriented edges. Each elementary plaquette maps to a plaquette, possibly with reversed orientation, so the curl pulls back as well. The multiplicities on this enlarged cube are bounded absolutely. Multiply the pulled-back cochain by an anchor cutoff equal to one on B, zero near the outer boundary, with first differences \(O(1/n)\), and extend by zero. For small n one can just use zero extension and enlarge the absolute constant. The resulting \(\tilde a\) satisfies
\[
     d_1\tilde a|_B=u,\qquad
     \|d_1\tilde a\|\le C(\|u\|+\|a\|/n)\le C'\|u\|.
\]
Pair its curl with the zero extension of u. The pairing is \(\|u\|^2\) and is unchanged on projecting the zero extension by \(\Pi\). Cauchy proves (2).

With three colors suppress the tensoring of U with the color identity and put \(C=U^*\Pi U\) in this convention. Write m for the new dimension. The curl on cochains zero on the coordinate tree is bijective onto \(\mathcal C\) before tensoring. Indeed the triangular face evaluation of SEED70 §1 is injective there, and any edge cochain can be made zero on the tree by adding a gradient. In particular m is three times the number of chords, \(m\le C_1 n^4\).

### 2. Observation coordinates and their chart

Use the SEED70 frame at zero and the complete list of framed chord links \(L_e\) in B. They are an equivalent observation to its selected T, and the same root symmetry and information identity apply. Use the positive-real branch on the **chords**, with \(y_e=\operatorname{Im}L_e\). Set
\[
 \delta=\beta^{-1/2},\quad F_f=\delta^{-1}\operatorname{Im}T_f
          \quad(f\text{ any internal face}),\qquad
                H=U^* F,\qquad h(y)=\delta H .
\]
The new \(T_f\) on all faces are the framed plaquette products. Choose a small absolute \(a_0>0\) and take the chart
\[
                        \max_e |y_e|<a_0 n^{-5/2} .                \tag{3}
\]

At zero \(h'(0)\) is the open curl on the chord variables followed by \(U^*\). Its inverse has norm at most \(C_2 n^2\). Indeed the triangular minor in SEED70 §1 reconstructs one chord by a signed sum of at most \(4n\) selected face entries, following the successive decreasing suffix coordinates. Each selected face can occur in at most \((n+1)^3\) such sums since the direction and its coordinate prefix through that direction are fixed. The row and column sum bound gives the assertion, since U has norm one. Moreover
\[
        \|h'(y)-h'(0)\|_{\rm op}\le C_3\max_e |y_e|
\]
by the bounded row and column incidences of the four-link products before projection. On the convex domain (3) integrate the difference of derivatives along a line. For small enough \(a_0\), h is injective, smooth, and has inverse derivative norm at most \(2C_2 n^2\). In particular H determines every chord on this chart. The inverse does not have to determine which branch was observed outside it.

### 3. Vector fields and estimates before inversion

Index the uncompressed cochains by all oriented positive internal faces with their three colors. Use the original point generators of SEED70 §2, denoted by \(P^0_a\) with scores \(Z^0_a\). Thus the cutoff cochain about f is \(v_f\) at radius \(r=\lfloor 2^{-20}D\rfloor\), with \(D=\min(d,M^2)\). Choose \(C_0\) large enough for every cutoff to be flat on B with fixed incidence margins. This holds also when \(D=M^2\) since \(n\le J^{1/4}\le C M\). Put
\[
        P=U^*P^0,\qquad Z=U^*Z^0,\qquad
         A_{ab}=P_a H_b,\qquad K_{ab}=P_a Z_b,\qquad
                     e=J^{-1/2}+d^{-2}.
\]
Here P is a list of m vector fields. They satisfy SEED70 (3) with the displayed Z. In the rest of this proof use Euclidean or Hilbert–Schmidt (HS) norms for arrays unless an operator norm is indicated, and probability q-norms of those lengths for random arrays. All constants are independent of n. We have
\[
 \begin{split}
   \|H\|_8+\|Z\|_8&\le C_4 n^2,\qquad
            \|H-Z\|_4\le C_4 n^2 e,\\
   \|K-C\|_2&\le C_4 n^4(\delta\sqrt n+D^{-4})\le C_5 n^4 e^2 .
 \end{split}                                                       \tag{4}
\]
The first line follows by taking the component bounds before applying \(U^*\), then summing squared norms. At each internal face the proof of SEED69 (1) starts at offset at most n, with fixed initial order four and auxiliary length comparable to J. All its paths fit for large coupling since \(n/J\to0\). The comparison between D and \(M^2\) in SEED70 §2 is uniform because on the differing cochains the distance to zero is at most a constant times the distance to the face. The mean square derivative calculation there has the same curl tail \(O(D^{-4})\) per matrix entry. Its direct insertion error in second norm is now \(O(\delta\sqrt n)\). Indeed each squared point cochain sums with weight one plus root distance to at most \(C(n+1)\). The deviations of links at root distance t cost \(C\delta\sqrt{1+t}\) by SEED60 (1). In the sum of products of two cochains put the square-root weight on one and use Cauchy. The frame differentiation score still costs \(C\delta\) by the uniform path bound. This proves the second line by summing squares and compressing on both indices. We used
\[
       \delta\le J^{-3/2},\quad n\le J^{1/4},\quad D^{-4}\le C e^2 .
\]

We next prove the following bounds on the chart, inserting its indicator in probability norms:
\[
 \begin{split}
  |A-C|_{\rm HS}&\le C_6 n^{5/2}\max_e |y_e|,\qquad
                        \|A-C\|_8\le C_7\delta n^3,\\
  |P A|_{\rm HS}&\le C_7\delta n^3,\qquad
                    |P P A|_{\rm HS}\le C_7\delta^2 n^{7/2}.
 \end{split}                                                       \tag{5}
\]
All vector field indices count in the HS norms. For one fixed link \(e'\) of B, the coefficients of its left and right framed motion, omitting \(\delta\), have Euclidean norm at most \(C\sqrt n\) **over all point fields**. In fact an individual link-speed list has bounded norm by summing a squared inverse cube. For a path from zero to a vertex x, bound the square of the list of path sums by
\[
     C\sum_{h,k\in{\rm path}(x)}
                      (1+|x_h-x_k|_\infty)^{-2}\le C'n .
\]
The convolution is SEED69 (13). For each h the sum over k is bounded by splitting the path into four monotone runs, then there are \(O(n)\) choices of h. This also covers fixed color multiplicities.

For each face the framed variations differentiate a bounded product of quaternion matrices. A first insertion on a framed link uses the deterministic left and right coefficients just bounded, by SEED54c §2. Further variations differentiate the link matrices with those same deterministic coefficient lists, including in different colors. Thus for the derivative of order j of a single scaled framed face the tensor norm over the original point directions is at most
\[
                           C_j\delta^{j-1} n^{j/2}
                                      \qquad (j=1,2,3).
\]
For \(j=1\), subtracting the value at identity inserts a further factor \(C\sum_{e'\in f}|L_{e'}-1|\) by telescoping. On (3) this is bounded by \(C\max |y|\), and in eighth norm it is \(O(\delta\sqrt n)\) by SEED60. At identity the derivative is exactly the compression of the infinite curl projection before changing basis. Sum the squared bounds over the faces, then contract U on the indices, proving (5). In particular the derivatives of A have been estimated along P directly, without using a growing inverse chart derivative for each field.

### 4. Uniform lift and the second-order entropy cost

Decrease \(a_0\) if necessary. Equations (2),(3),(5) give \(R=A^{-1}\) on the chart with uniformly bounded operator norm. Differentiate the inverse with the displayed fields in their actual order. We have
\[
 \begin{split}
   \|R-C^{-1}\|_8&\le C_8\delta n^3,\qquad
               |PR|_{\rm HS}\le C_8\delta n^3,\\
   |PPR|_{\rm HS}&\le C_8\delta^2(n^{7/2}+n^6)
                                    \le C_9\delta^2 n^6 .
 \end{split}
\]
For example, two first derivative arrays in an inverse product cost at most the product of their HS norms, with bounded intervening operators. Define
\[
       \mathcal L_b=\sum_a R_{ba}P_a,\quad
       D'_b=(C^{-1}H-R Z)_b+\sum_a P_a R_{ba}.
\]
Taking the trace of two indices of an array costs at most \(\sqrt m\le C n^2\). The fields \(\mathcal L\) give the ordinary derivatives on functions of H. The defect in the lifted conditional identity of SEED70 (7) satisfies
\[
 \begin{split}
    \|D'\|_4 &\le C(n^2e+\delta n^5)\le C'n^2 e,\\
    \|\mathcal L D'\|_2
         &\le C(n^4 e^2+\delta n^5+\delta^2 n^8)
                                                   \le C'n^4 e^2 . \tag{6}
 \end{split}
\]
For the first bound split off \(C^{-1}(H-Z)\), use (4) on Z and the eighth norm of \(R-C^{-1}\), then the trace bound on PR. In the derivative, the principal matrix difference up to transpose is \(C^{-1}-R K R^{\mathsf T}\). Its norm costs \(C(n^4e^2+\delta n^3)\) by (4) and the bound on R. The term from PR times Z costs \(C\delta n^5\). The differentiated divergence term uses PPR and one trace. Absorption follows from \(\delta\le J^{-3/2},e\ge J^{-1/2}, n\le J^{1/4}\). No independence of the coordinates enters these estimates.

### 5. Smooth observation flag and its actual probability

Let \(\chi_0\) be a fixed smooth radial function on three-space between zero and one, equal to one up to radius \(1/3\) and zero from \(2/3\) on. On (3) take
\[
        \chi=\prod_{e\ {\rm chord}}\chi_0(n^{5/2}y_e/a_0).
\]
Set \(\chi=0\) on all other branches and off the chart. The support is strictly interior. Given the chord links draw a success flag with probability \(\chi^2\), using independent additional randomness. The unconditional failure probability satisfies
\[
                     b\le C n^4\exp(-c\beta/n^6).                 \tag{7}
\]
Indeed a failure requires some chord with \(|L_e-1|\ge c' n^{-5/2}\), including any chord with nonpositive real part. Each is bounded in distance by the sum of at most three width-one rectangle distances through runs of length at most n by the coordinate swaps of SEED69 §1. Apply SEED60 (1) to the three strips with a fixed fraction of that threshold and sum over the chords. Here \(\beta/n^6\ge\sqrt\beta\). There is no assertion about this tail at arbitrary fixed pins.

The first two derivatives of \(\chi\) in the observation variable H are polynomially bounded uniformly. For explicit crude bounds, each entry in the y-gradient costs \(Cn^{5/2}\), each entry in the y-Hessian \(Cn^5\). Their norms cost at most \(Cn^{9/2},Cn^9\), respectively. On the chart
\[
         \|y'(H)\|_{\rm op}\le C\delta n^2,\qquad
             \|y''(H)\|_{\rm bilinear}\le C\delta^2 n^6 .
\]
Indeed the forward map h has bounded second derivative as a bilinear map by bounded incidences and the uniformly smooth unit-quaternion chart there. Use the inverse derivative from §2 three times for the second bound. Thus the gradient in H has norm at most \(C\delta n^{13/2}\), and its Hessian has HS norm at most \(C\delta^2 n^{15}\), allowing \(\sqrt m\) for conversion of a scalar Hessian operator norm. Both derivatives vanish except where some chord reaches the threshold used in (7). The probability of that region has the same upper bound as (7), even if the flag succeeds there.

For each exterior reading take the subdensity g of H on the chart against \(G=N(0,C)\) and let \(u=\chi\sqrt g\), extended smoothly by zero. By SEED70 §4 the uncut Hessian of \(\sqrt g\) divided by \(\sqrt g\) is one half of the conditional mean of \(\mathcal L D'+D'(D')^{\mathsf T}\) up to transpose, minus one quarter of the outer product of the conditional mean of \(D'\) with itself. All these means condition on the actual H, exterior and branch. Jensen with (6) bounds the integrated squared Hessian on the chart in exterior average by \(C n^8 e^4\). The Hessian term with two derivatives on \(\chi\) integrates at most a polynomial times (7). For the mixed term use the conditional gradient formula and Cauchy to bound its contribution by a polynomial times the square root of the bound in (7) times \(\|D'\|_4^2\). This proves
\[
                 E_{\rm ext}\int\|\nabla^2 u\|_{\rm HS}^2\,dG
                                                  \le C n^8 e^4 .
\]
The root still acts by all simultaneous rotations and the projection U acts on the face indices only. The chart, flag and G are invariant, so the Gaussian mean of the gradient is zero at each exterior. By SEED70 (10), with \(\|C\|\le1\), the average Gaussian entropy of \(u^2\) is at most \(C n^8e^4\).

The nonroot tree coordinates are independent of the chords and exterior as in SEED70 §1. On success H determines all chords by §2. On failure use product Haar on the chords, with density bound \(\exp(C\beta n^4)\) before the flag from the incident plaquettes. Exactly as in SEED70 §5 the flag and failure terms cost at most
\[
              h_{\rm bin}(b)+C\beta n^4 b+b\log(1/b)
\]
where \(h_{\rm bin}\) is binary entropy. This is absorbed by \(C n^8e^4\) by (7). Using \(e^4\le 8(J^{-2}+d^{-8})\) proves (1).

### 6. Extent of the observation

For a list of such cubes on the same finite torus and any reading Y with each \((Y,X_{<i})\) jointly exterior to cube i at its stated distance, the KL from the product of their individual laws and the marginal of Y is at most
\[
                       C\sum_i n_i^8(J^{-2}+d_i^{-8}) .
\]
The conditional information sum uses the actual previous **whole** cubes. For example at \(s\ge\beta^{1/3}\) choose \(n=\lfloor\beta^{1/24}\rfloor,\ d=\lceil J^{1/4}\rceil\). One cube costs \(O(\beta^{-1/3})\), and \(o(\beta^{1/3})\) of them can be used if separated with the stated support margins. One can include a full earlier-neighbor and shell reading in Y when it is exterior to all cubes, as in SEED69b §4. The same argument applies to any smaller observations on those cubes.

## Not done / not checked

**GAP:** This pays for actual links on growing subboxes. It spends the eighth power of each width and requires a separation margin. At a complete interface the cost and the margin are both obstructions to direct use. The information in the remaining links conditional on these boxes is unpriced. The order of limits is the issued cutoff first, then the same outer returns. No spectral or continuum mass gap is inferred.

## Resume here

Replace a sum over many small boxes by one joint chart or bound the additional information from filling the gaps, keeping the conditioning on the already observed links.
