# YM-PAIR1d. Removing temporal pins from conditional Wilson columns

## Result

For one active spatial column the PAIR1b multi-step loss estimate survives integrating **every temporal link**. For many columns, the same conclusion holds when each connected free part of a temporal layer meets at most one active spatial edge. Six classes on even spatial tori, or nine on general spatial tori, suffice to cover all spatial links while freeing the temporal links at every active tail.

At each traversed slab with a free temporal endpoint one can also multiply the correlation bound by \(\tanh(5\beta)\). The extra exposed variance is nonnegative and can be strictly positive even for a gauge-invariant spatial plaquette. A lower bound of the required size for the CL scores remains open.

## Labels

**Conjectured** pending independent paper review. Conditional finite-volume theorem using the two-step estimate of PAIR1b. No measurements.

## Evidence

I used PAIR1b (db04b7878) §§4–6, GLUE6j (8a32c425f) §2, and CL and CM at 66889ec30. The PI independently checked the swapped-rotation argument.

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
sed -n '84,116p;123,169p' "$N/YM-PAIR1b-time-columns.md"
git show 8a32c425f:"$N/YM-GLUE6j-martingale-shells.md" | sed -n '61,70p'
sed -n '28,131p' "$N/YM-R552cl-angular-memory.md"
sed -n '26,88p' "$N/YM-R552cm-parallel-loss.md"
~~~

### 1. Free variables and the slab integral

Use the full isotropic periodic SU(2) Wilson law with Haar probability links and weight \(\exp(\beta\sum_p\operatorname{Re}U_p)\), \(\beta\ge0\), with real part equal to half the fundamental trace. All sides have at least four sites. Keep the probe slice \(X=X_D\) and return slice \(C=X_0\) fixed. Let T be a consecutive interval strictly after X and before the next C. A is a deterministic set of positive spatial edges with no two in one elementary spatial face. Leave all copies of A in T free.

A time slab between adjacent slices j and \(j+1\) contains temporal links \(u_v\) indexed by spatial vertices v. A temporal plaquette on edge \(e=(v,w)\) has scalar part
\[
           x_e\cdot (u_v y_e u_w^{-1})                            \tag{1}
\]
for spatial quaternions \(x_e,y_e\) at the two times. This uses the real part of \(u_v y_e u_w^{-1}x_e^{-1}\). Call a square active when at least one of those spatial variables is free. In each slab leave an arbitrary deterministic subset of temporal vertices free subject to the following condition.

**Separation.** In the spatial nearest-neighbor graph induced on those free vertices, each connected component intersects the endpoints of at most one distinct active edge. Test this in each slab separately, including the boundary slabs of T.

In particular either end or both ends of a single active edge can be free. Two free ends of that edge lie in the same component. Slabs without active squares need no restriction. Write H for the exterior fixing all temporal links and all spatial links except the selected columns. Write B for the smaller exterior obtained by forgetting the selected temporal links in H.

For the Wilson conditional law given B, remove the active temporal squares temporarily. All remaining temporal terms in that slab depend only on its temporal links and fixed spatial links. They give a product of probability measures on the free components after separate normalization. Pinned neighbors shared by components are fixed data. No temporal plaquette uses two distinct slabs. All normalization factors at this stage depend only on B. Denote the resulting probability law of the map \(O:y\mapsto u_v y u_w^{-1}\) at the active square by \(\sigma_{e,j}\), allowing a point mass. It may reflect interactions throughout a large component.

Restoring the active squares and integrating gives the factor
\[
       L_{e,j}(x,y)=\int e^{\beta x\cdot O y}\,\sigma_{e,j}(dO).  \tag{2}
\]
There is one such integral per active square because the reference components are disjoint for different active squares. This is an identity for the unnormalized weights with a single final normalization. The rotations under the **restored** law can depend on the spatial spins. Averaging already normalized path predictions with the reference rotation probabilities would generally be wrong.

Spatial faces give only single-spin weights by the choice of A. Boundary slabs with one fixed spatial argument in (2) also give single-spin weights, possibly nonlinear. The conditional spatial distribution therefore factors over e into open paths with edge weights (2) and positive site factors. At a site interior to T the site factor is exactly a linear tilt from its spatial faces. The endpoint weights can be arbitrary in the next argument.

### 2. Correlation through independent slab integrals

Drop the edge index. In a pair of consecutive slabs internal to T let the intermediate spin have field b. Integrating it gives
\[
 K(x,z)=\int Z(|b+\beta O_1^T x+\beta O_2 z|)
                         \,\sigma_1(dO_1)\sigma_2(dO_2),          \tag{3}
\]
where \(Z(r)=\int_{S^3}e^{r x_1}\,dx\). The transpose denotes the real orthogonal adjoint. The log cross-ratio diameter of (3) is bounded by \(2\log Z(2\beta)\). To see it expand \(K(x,z)K(x',z')\) with independent copies of both rotations. Use PAIR1b (4) at the four arguments
\[
         O_1^T x,\quad {O'_1}^T x',\quad O_2z,\quad O'_2z'.
\]
The resulting upper product pairs the first with the fourth and the second with the third, times \(Z(2\beta)^2\). Swapping the independent right draws preserves the integration law, giving exactly \(Z(2\beta)^2 K(x,z')K(x',z)\). The underlying fixed-rotation inequality follows from convexity of \(\log Z(|v|)\) in v and concavity in \(|v|^2\), as shown in PAIR1b §4. The single-edge diameter is at most \(4\beta\) since its integrand lies in \([e^{-\beta},e^\beta]\).

Here is an additional factor when the temporal endpoint itself is free. For a slab in (3), use the rotated argument \(s=O^T x\) on the left or \(s=Oz\) on the right. Its reference kernel from the argument x or z to s has Haar density J satisfying
\[
       \frac{e^{-5\beta}}{Z(5\beta)}
         \ \le\ J\ \le\ \frac{e^{5\beta}}{Z(5\beta)} .            \tag{4}
\]
Indeed in the deleted-square law condition on every other temporal variable of that slab. The free endpoint meets exactly five remaining temporal squares, giving a spherical tilt of field length \(l\le5\beta\). With the opposite temporal endpoint fixed the map from this quaternion to s is an isometry for each fixed spatial argument, even if inversion occurs. The density thus lies between \(e^{-l}/Z(l)\) and \(e^l/Z(l)\). These bounds widen with l since \(|(\log Z)'|<1\). Averaging proves (4). The reference law used for this averaging is independent of the spatial arguments. No independence of the two temporal endpoints inside their component is required.

Thus J has log cross-ratio diameter at most \(20\beta\). A fixed rotation instead gives a deterministic isometry, for which use norm one. Factor (3) as a chain with intermediate rotated arguments, using a J at either free end and the fixed kernel \(Z(|b+\beta s+\beta s'|)\) between them. The joint weights in this enlarged chain include the original endpoint factors and are normalized together. In each adjacent marginal, the other path integrals supply positive single-end factors. A kernel of diameter \(\Delta\) has centered prediction norm at most \(\tanh(\Delta/4)\) for any such factors by GLUE6j (5). This also works when J is traversed in reverse by adjunction. For a leftover single slab one can likewise insert the rotated argument on one side of \(e^{\beta s\cdot y}\). Count at most one J per slab.

Pair consecutive slabs, retaining a last single slab if needed. For a separation n inside T let \(k_e\) count the traversed slabs of e having at least one free temporal endpoint. Composition of centered prediction operators with their actual marginals now gives
\[
 r_e\le R_n(\tanh(5\beta))^{k_e},\qquad
 R_n=\left(\frac{Z(2\beta)-1}{Z(2\beta)+1}\right)^{\lfloor n/2\rfloor}
                  (\tanh\beta)^{n\bmod 2}.                      \tag{5}
\]
An exponent zero means a factor one. All sites integrated between the two endpoints of a paired step are interior to T. Outside tails of the path enter only as weights at the two queried times. This argument does not extend the sharper triple result PAIR1b (3) to nonlinear endpoint messages.

### 3. Geometries and a control on coupling between columns

* For one spatial edge in A per slice, leave all temporal layers entirely free. There is at most one active square in any layer, regardless of its size, and \(k_e=n\). This removes all temporal observations, with the remaining spatial exterior still fixed.
* For a parallel class choose a coordinate direction and a vertex color in a proper coloring of the spatial graph. Take the positive edges in that direction starting at that color. Two parallel edges of a square have neighboring tails, proving the spatial-face condition. Free only the temporal vertices at the selected tails on the slabs meeting T. They form isolated vertices. No selected tail is a head of another selected edge. Each meets exactly one active edge, so \(k_e=n\). On all-even spatial tori parity provides two colors. In general, properly color each cycle by \(0,1,2\) (alternate 0 and 1, changing the final vertex to 2 for odd length), and sum the three colors modulo three. Thus six or nine direction-color classes cover the spatial links. The same construction works using heads instead of tails.
* For an induced matching one may free both ends of each selected edge, as each component is just that edge. A large component can also be used if it meets only that one active edge.

With several columns and all temporal links free in a slab, the reference expectation of the product of the active-square weights need not factor. Even abstractly, if two rotations are the same random sign times identity with equiprobable signs, the integrated weight is \(\cosh(\beta(s_1+s_2))\) for the two unrotated dot products. At \(s_1,s_2=\pm1\) its two-by-two determinant is \(\cosh^2(2\beta)-1>0\) for positive coupling. This illustrates the missing inference for correlated draws, without claiming that discrete law occurs in the Wilson model.

### 4. The gain in exposed variance

For the original CL score \(g_i\) use the full-field mixture \({\cal M}=(1-\theta)\mathbb P(\cdot\mid R_j)+\theta\mathbb P(\cdot\mid R_j,U_j=u)\) in PAIR1b §5. Both old readings \(R_j\) and the probe \(U_j\) depend only on C and X, hence are measurable in B. Disintegration gives the same conditional Wilson law given B for almost all data under either component, including singular probe conditioning. The score is a spatial-slice function with these parameters fixed. Terminal observation \(Z_{i+n}\) also consists of spatial links only. Thus integrating temporal links in (2) commutes with evaluating the two observables. Use the original brackets of CL over all readings, histories, probe values and \((1-\theta)d\theta\).

Set \(V_i(B)=\langle E_{\cal M}\operatorname{Var}_{\cal M}(g_i\mid B)\rangle\), and define \(V_i(H)\) likewise. At the same T and A, with nonempty A and both observed times in T,
\[
 \begin{split}
 V_i(B)&=V_i(H)+
 \left\langle E_{\cal M}\operatorname{Var}_{\cal M}
             (E_{\cal M}[g_i\mid H]\mid B)\right\rangle,\\
 E_i-E_{i+n}&\ge
   [1-R_n^2(\tanh(5\beta))^{2\min_e k_e}]\,V_i(B).               \tag{6}
 \end{split}
\]
The first line is the tower identity. For the second, condition the terminal loss in PAIR1b (7) further on B. The conditional input and output variables still free are the selected spatial links. By the product over columns and the orthogonal expansion over nonempty subsets of centered coordinates, the squared prediction factor is at most the largest squared bound (5). This is the same tensor argument as CM §3. The conditional prediction error is at least the stated fraction of the conditional variance. No addition over different choices of B is warranted. The best right hand side of (6) can be used as \(L_i\) in PAIR1b (9)–(10), with the same stride count.

Strict improvement in the first line can occur for a gauge-invariant Wilson observable. Work in the ordinary unconditioned Wilson law at \(\beta>0\). Free only one spatial edge at two successive interior times and the tail temporal link u between them. Use as test the real plaquette containing that spatial edge at the first time, in any spatial plane containing the edge. Fix all remaining links first at identity. Then the test is \(t=\operatorname{Re}x\) and the joint weight of the two spatial links given u is proportional to
\[
         \exp\{\beta(5\operatorname{Re}x+
                  5\operatorname{Re}y+x\cdot u y)\}.
\]
Each spatial variable has five fixed staples besides the shared square. At \(u=\pm1\), integrating y makes the weights of x proportional to
\[
                e^{5\beta t} Z(\beta\sqrt{26\pm10t}).
\]
Their plus-to-minus ratio is strictly increasing in t. Hence the plus mean of t is strictly larger by positive covariance of t with this ratio under the minus law. All conditional densities are positive continuous and the conditional means vary continuously with the pins. The difference persists in neighborhoods of those two u values and a common open neighborhood of identity for the other links. These have positive Wilson probability, proving a strictly positive extra variance. This check uses the first identity in (6) for an ordinary test, without the CL brackets.

## Not done / not checked

**GAP:** The example supplies no quantitative lower bound for the CL scores. The factor \(\tanh(5\beta)\) tends to one as the bare coupling grows. The spatial exterior can still predict nearly the entire test. No passage from a single column to a simultaneously free interacting spatial layer, no measurement and no continuum sign or gap are asserted.

## Resume here

For several active columns, examine the dependence of the reference temporal integrals across components when a separating pin is removed. The local obstruction is the joint expectation of the factors (2). A useful estimate would compare its action on the actual score with the independent-component calculation, paying for the resulting change in exposed variance. Require any physical input at every sufficiently late issued period and then every sufficiently late cutoff there, taking the cutoff limit before the same outer return.
