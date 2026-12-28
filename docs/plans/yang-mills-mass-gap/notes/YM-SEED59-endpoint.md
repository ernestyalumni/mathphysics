# YM-SEED59. The quarter-power Wilson strip endpoint

## Result

Use the ordinary periodic SU(2) Wilson law of SEED58 on sides \(4s,8s,8s,8s\), with \(\delta=\beta^{-1/2}\) and \(\beta\) sufficiently large. For the geodesic distance \(d(U,1)\) of a coordinate rectangle holonomy of width one and length m I obtain
\[
 \boxed{\displaystyle
 \|d(U,1)\|_p\le D\delta\sqrt{pm}
 \quad(1\le m\le T\le s,\quad pT^3\ge\log\beta,\quad
                      pT^4\le c\beta).}                            \tag{1}
\]
Here p is any even integer at least two and T is an integer. Constants \(D<\infty,\ c>0\) are absolute. For each fixed p the estimate with a constant depending on p and \(C_0\) extends by subdivision to \(T\le\min(s,C_0\beta^{1/4})\) under the same lower gate. This includes the endpoint left open by SEED58.

The key is a simultaneous induction on the length and moment order. Passing from \((T,p)\) to \((\lceil T/2\rceil,8p)\) preserves the lower gate for the seam cost and decreases the upper product that pays for nonlinear errors. The pressure calculation uses a fourth-power penalty on the actual tree. No maximum over chord angles occurs in the induction.

## Labels

**Conjectured** pending independent review. **Source-claims** for SEED4, SEED51, SEED53, SEED56–58. The PI supplied the pressure penalty for paths on one signed coordinate tree. Author-side readers checked the pressure, induction and uniform moment costs. Paper only.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in SEED4-first-mask SEED51-prediction SEED53-plane SEED56-rectangles SEED57b-pairs SEED58-bootstrap
do
    git show 724fda243:"$N/YM-$f.md" | grep -n '^###'
done
~~~

### 1. A pressure estimate with constants independent of p

Use the SEED56 §5 occupied slot of side \(S-1\in[\ell,2\ell]\) for a prescribed integer \(\ell\) between a large fixed constant and \(\min(s,\beta^{1/4})\). Inside the slot take a signed coordinate tree starting at any of its sites. Paths take the coordinates in a fixed order, signed according to the endpoint. Their prefixes are canonical and they stay in the box. On distinct internal faces f let \(g_f\) be these tree paths to the chosen starting corners. Use deterministic real weights with \(\|e\|_{\ell^2}\le C_0\ell^{-2}\), and put
\[
 X=\sum_f e(f)\sqrt\beta\,\operatorname{Im}(g_f U_f g_f^{-1}),
 \qquad D_4=\sum_{\text{slot chords }e'} |y_{e'}|^4 .
\]
Here y is the shortest logarithm in that tree gauge, including **all** chords of the slot. I use
\[
 \boxed{\displaystyle
 \|X\|_p^2\le
    C\frac{\ell^3+\log\beta+p}{\ell^4}
                      +C\beta\ell^{-3}\|D_4\|_{p/2}.}              \tag{2}
\]
Probability norms of random vectors use their Euclidean lengths. Constants here can depend on \(C_0\).

On the open slot B write \(\xi=\sqrt\beta Q_B^{1/2}y\) with the scalar curl Gram on the three chord components as in SEED56 §1. In this chart the four-coordinate nonlinear face remainder has squared norm at most \(C D_4\) throughout the chart, by bounded second derivatives on the closed log balls and bounded incidence. Hence
\[
 \beta S_B\ge(1-1/\ell)|\xi|^2/2-C\beta\ell D_4,\qquad
                    |\ell^2 X-K\xi|\le C\sqrt{\beta D_4}.
\]
The measurement paths are tree paths, so the linear map K uses the curl isometry, has rank at most three and has norm at most \(C_0\). There is no further path rotation error. With a small fixed \(c_1>0\) and a sufficiently large fixed \(C_1\), insert
\[
                 J=\exp(c_1\ell^4|X|^2-C_1\beta\ell D_4).
\]
The penalty absorbs the nonlinear costs pointwise. Bound the chart density by its value at zero and integrate over the enlarged Gaussian domain as in SEED56 §2. A precision loss \(1/\ell\) in \(O(\ell^4)\) coordinates and a small fixed loss in at most three directions give the open integral bound \(G_B e^{C\ell^3}\), with \(G_B\) the tree-independent tangent normalization.

The unmodified denominator with the boundary restriction has lower bound \(G_B e^{-C\ell^3}\) by SEED58 §1. That proof extends down to the fixed lower length here. In fact the truncation loss in probability before taking the logarithm is at most \(C\ell^4 e^{-c'\beta/\ell^2}\), the expected chart loss is at most \(C\ell^5/\beta\), and the fourth-order action loss is at most \(C\ell^7/\beta\). All suffice uniformly for \(\ell^4\le\beta\). Use the modified boundary tree there, with the same \(G_B\).

Reflect J as a whole with the penalty and tree. The slot construction, rectangle bounds on the gaps and seam integration of SEED56 §§4–5 now give
\[
             \log E J\le C(\ell^3+\log\beta).
\]
Indeed the log price before taking the root over occupied slots is bounded by \(C(W/\ell+(W/\ell^4)\log\beta)\) at volume W. Keep the second term even for small slots. The number of slots is comparable to \(W/\ell^4\). Both X and the penalty enter the same expectation in the original law. The positive part of
\[
      |X|^2-(C_1/c_1)\beta\ell^{-3}D_4
                 -C'(\ell^3+\log\beta)/\ell^4
\]
has upper tail \(e^{-c_1\ell^4 t}\) at \(t>0\). Its \(p/2\) norm is at most \(((p/2)!)^{2/p}/(c_1\ell^4)\le Cp/\ell^4\). This proves (2).

### 2. Set up the induction

Use the point cochains and scaled scores of SEED57b. Two estimates with explicit moment growth are
\[
 \|U_f-1\|_p\le C\delta\sqrt p,\qquad
 \|1-\operatorname{Re}U_f\|_p\le C\delta^2 p,\qquad
 \|Z_{v,i}\|_p\le\sqrt{24(p-1)}\,\|v\|_{\ell^2}.                   \tag{3}
\]
The first two follow from \(E\exp(\beta(1-\operatorname{Re}U_f)/2)\le512\) in SEED4 §3 and \(|U_f-1|^2=2(1-\operatorname{Re}U_f)\). For the last apply Haar integration by parts to \(Z_{v,i}^{p-1}\) using the Hessian bound of SEED57b (6). It applies to any deterministic real cochain on the lifted patch with the same rooted color i. All constants below are independent of the number of induction steps.

Prove (1) by strong induction in T for all eligible p on the same torus. Fix a sufficiently large absolute integer \(T_b\) so that for \(T>T_b\) the radii
\[
                    r=\lfloor2^{-20}T\rfloor,\qquad \ell=16r
\]
fit the preceding construction with \(\ell\asymp T\). For \(T\le T_b\), the rectangle is a product of m based faces and the triangle inequality with (3) proves (1) with an absolute factor \(C\sqrt{T_b}\). For larger T put \(T_0=\lceil T/2\rceil,\ p_0=8p\). Then
\[
       p_0 T_0^3\ge pT^3,\qquad p_0 T_0^4\le pT^4
\]
since \(8((T+1)/(2T))^4\le1\) for \(T\ge6\). Thus the claimed strip estimate at \(T_0,p_0\) with constant D is available.

Subdivide any strip of length at most \(2T\) into at most four predecessor strips. The holonomy factors up to conjugations and change of base, so the geodesic triangle inequality applies by SEED58 §4. Every ordinary signed-coordinate framed link in the patch of radius \(T+4r+8\) uses at most three such strips by the path exchanges of SEED58 §3. The same holds for every chord in the slot of §1 for the above \(\ell\). Consequently in either frame
\[
          \|d(U_e^g,1)\|_{2p}\le C D\delta\sqrt{pT}.               \tag{4}
\]
This also holds at order \(8p\). We may choose any fixed coordinate order without permuting periods. The lift fits since \(T\le s\) and the shortest period is \(4s\).

### 3. A uniform point estimate and the return to strips

For any face q within distance T of the root, take \(v_q,w_q,e_q\) at radius r from SEED58 §2. Form the smooth measurement with weights \(e_q\) in its own coordinate tree rooted at q's base. Its support fits well inside an \(\ell\)-site cube placed inside the occupied slot, with \(\|e_q\|_{\ell^2}\le C\ell^{-2}\). By (4) on that slot,
\[
      \|D_4\|_{p/2}\le C\ell^4 D^4\delta^4(pT)^2 .
\]
This uses Minkowski on the sum of fourth powers, requiring only \(2p\) moments. Thus (2) and \(pT^3\ge\log\beta\) give
\[
                     \|X\|_p\le C\sqrt{p/T}
                                      +C D^2\delta p T^{3/2}.      \tag{5}
\]
For the conversion to the original frame, take the common rotation from the measurement root. Each remaining path uses \(O(r)\) links in the original frame. Apply (4) to each link and (3) to the scaled face, both at order \(2p\). The counting first norm of \(e_q\) is bounded, hence the price is at most \(CD\delta p T^{3/2}\).

In the residual identity of SEED58 §2, each direct incidence compares a bounded-length prefix rotation of a scaled face to that same face. Hölder costs \(CD\delta p\sqrt T\) by (3),(4). For the cube relation the additional nonlinear products in the imaginary part cost at most \(C\delta p\) per cube. Indeed after removing the prefix conjugations compare a product of three face quaternions to its constant and linear terms by telescoping twice with unitary prefixes. The error divided by \(\delta\) costs a bounded sum of products of two deviations divided by \(\delta\), to which (3) applies. The first norms of \(v_q,w_q\) are \(O(r)\). Therefore
\[
    \|F_i(q)-Z_{v_q,i}\|_p
       \le C\sqrt{p/T}+C(D^2+D+1)\delta p T^{3/2} .                \tag{6}
\]
The same estimate holds in each of the three colors separately. No probability bound on a union over the measurement sites entered this calculation.

Use the width-one strip expansion SEED58 (4), choosing the short direction first in the coordinate order. At moment p the error on the full quaternion minus 1 costs at most \(C\delta^2 p m^2\) by (3) and two telescopings, including the real deficits. The scaled linear sum before multiplying by \(\delta\) has score cost \(C\sqrt{pm}\) by (3) and the summable inverse-square convolution on a single run in SEED58 §3. Its residual cost is at most m times (6). Geodesic distance is bounded by \(\pi/2\) times the chord distance. Consequently
\[
 \begin{split}
 \frac{\|d(U,1)\|_p}{\delta\sqrt{pm}}
   &\le C_2+C_3(D^2+D+1)\delta\sqrt p\,T^2\\
   &\le C_2+C_3(D^2+D+1)\sqrt c .                               \tag{7}
 \end{split}
\]
Here \(m\le T\), including for the nonlinear product term. Choose D first, at least twice \(C_2\) and large enough for the base. Next choose \(0<c\le1\) so the second term is at most \(D/2\). This proves (1) with the **same** D at every stage. In particular (5),(6) are at most \(C\sqrt{p/T}\) with an absolute constant. The moment cost of repeated calls has been absorbed in the two products involving T and p.

### 4. Endpoint and higher moments

For definiteness let \(s\ge M^2,\ M=\lfloor\beta^{1/12}\rfloor\) and
\[
                      T_*=\min(s,\lfloor\beta^{1/4}\rfloor).
\]
The following statements have constants independent of p. For every \(p\ge2\),
\[
 \begin{split}
 \|d(U,1)\|_p
   &\le C\delta\left(\sqrt{pm}+\beta^{-1/8}p^{5/8}m\right),
                                                   &&1\le m\le s,\\
 \|F_i(q)-Z_{v_q,i}\|_p
   &\le C\left(\sqrt{p/T_*}+\beta^{-1/8}p^{5/8}\right),
                          &&q\text{ based at the root}.           \tag{8}
 \end{split}
\]
The second line uses radius \(\lfloor2^{-20}T_*\rfloor\). For a fixed p the same point bound, with a p-dependent constant, holds throughout the patch of radius \(T_*\).

To prove (8) round p up to the next even integer if needed. Choose
\[
         J=\min(T_*,\lfloor(c\beta/p)^{1/4}\rfloor).
\]
If \(J\le T_b\), then for sufficiently large \(\beta\) we have \(p\ge c'\beta\). The triangle inequality on individual faces and (3) prove the first line. The point score has a uniformly bounded counting second norm for its cochain, so (3) on the face and the score suffices for the second. Otherwise \(pJ^3\ge\log\beta\) for large \(\beta\), since either \(J=T_*\ge M^2\) or \(pJ^3\gtrsim\beta^{3/4}p^{1/4}\). Also \(pJ^4\le c\beta\). When \(m\le J\) apply (1). For \(m>J\) necessarily \(J\) is of order \((\beta/p)^{1/4}\), as \(m\le s\) and \(c\le1\). Subdivide into at most \(2m/J\) pieces and use (1), giving \(C\delta m\sqrt{p/J}\). These arguments also extend (1) for fixed p to a fixed multiple of \(\beta^{1/4}\) under the original lower gate if \(s<M^2\), by using T itself in place of \(T_*\) in the definition of J.

At the root, apply (6) at J. Changing the radius back to \(\lfloor2^{-20}T_*\rfloor\) costs \(C\sqrt p/J\) by the tail of the inverse-cube point cochain and the score bound in (3). This proves the second line. For fixed p and other bases within \(T_*\), use the first line to bound every framed link in the \(T_*+4\lfloor2^{-20}T_*\rfloor+8\) margin by \(C_p\delta\sqrt{T_*}\) in \(L^{2p}\), subdividing into boundedly many strips if necessary. Repeat (5),(6) at \(T_*\) with these bounds in (2). Now \(\delta T_*^2\le1\), which suffices with constants allowed to depend on p.

For fixed moments this last argument also gives the smooth test estimate of SEED58 (1) at the endpoint, with \(\ell\asymp T_*,\ \ell\le T_*\), for the original arbitrary deterministic paths of length at most \(C_0\ell\). First use (2) for the tree paths. In this frame a prescribed path differs from identity by a sum of \(O(\ell)\) link deviations in the distance bound. Pair with the scaled face by Hölder as in §3 and sum the bounded first norm of the weights. The extra cost is at most \(C_p\delta T_*^{3/2}\le C_p/\sqrt{T_*}\).

## Not done / not checked

**GAP:** The strip estimate for \(m\gg\beta^{1/4}\) includes a term linear in m. This argument does not show decorrelation across a full physical distance or control an arbitrary normalized transfer mode. In particular (8) is an ordinary moment bound, with no claim uniform over fixed exterior values.

## Resume here

Use the larger radius for moment bounds before projecting onto the original exterior. Apply the signed response with the original integration supports. Keep the extra precision on moment growth for the actual residual at the common root.
