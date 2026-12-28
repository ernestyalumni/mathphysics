# YM-SEED15. Information through the retained Wilson walls

## Result

Use the **actual early prefix** of SEED14 at 177bff7d0. The prefix contains the cell walls, the stems of the interior trees and the previously specified completed strips. Keep the physical opposite label even when moving the prediction input to a nearer skin. This note gives a two-sided estimate for the information in that prefix and in its complement, including their losses in one layer.

For large integer H take
\[
 R=H^{10},\quad S=H^9,\quad s\ge(10R)^4,\quad
 \beta\ge(10R)^{80},\quad 2\le b\le H,\quad 4\le d\le H.           \tag{1}
\]
Here b is the integer cell width, d the integer separation and s the base cube side. For either direction in §1 let \(M_b(d)\) denote the early information and \(N_b(d)\) the remaining conditional information. With
\[
         l=\min(b,d),\qquad p_b(d)=\frac{d}{d+b\log(2l)},
\]
there are absolute positive comparison constants in
\[
 \begin{split}
 M_b(d)&\asymp (s/d)^3 p_b(d),\\
 N_b(d)&\asymp (s/d)^3 [1-p_b(d)],\\
 M_b(d)-M_b(d+1)&\asymp s^3 d^{-4}p_b(d),\\
 N_b(d)-N_b(d+1)&\asymp s^3 d^{-4}[1-p_b(d)] .                     \tag{2}
 \end{split}
\]
The differences require \(d+1\le H\). The order, prefix and label are identical on each side of a difference. In particular, at \(b=d=H\) the early information is of order \((s/H)^3/\log H\). When \(b\log(2b)=o(H)\), the late part at H is of order \(s^3 b\log(2b)/H^4\). The logarithm in the SEED14 sum is necessary there, at that intermediate width.

The benchmark below is a Gaussian **wall observation against a full translated plane**. It integrates out the holes by an orthogonal projection in whitened coordinates. The Wilson comparison pays a single tile error, with a smaller error for the late term. The estimates do not give a physical lower bound by extrapolation.

## Labels

**Conjectured** pending independent review. **Source-claims** for the dependencies, particularly SEED4 (6) and the pointwise R161b (1) estimate as used in SEED11. Three same-family readers contributed the logarithmic extension, parallel wall test and checks on the coordinate comparison. Paper only.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
git show 177bff7d0:"$N/YM-SEED14-late.md" | grep -n '^###'
git show 177bff7d0:"$N/YM-SEED11-propagated.md" | grep -n '^###'
git show 177bff7d0:"$N/YM-SEED13-attenuation.md" | sed -n '158,173p'
~~~

### 1. The retained channel

Use the same pure SU(2) density proportional to
\(\exp[-\beta\sum_f(1-\operatorname{ReTr}U_f/2)]\) against product probability Haar on the \(4s,8s,8s,8s\) torus. Let \(\partial_k\) read the positive links anchored on the one-anchor boundary of \([-k,s-1+k]^4\), with \(i=\lfloor s/4\rfloor,\ j=\lceil3s/4\rceil,\ X=\partial_i,\ Y=\partial_j\). Keep the rounded, clipped, normalized squared flux labels \(A(X),C(Y)\) with the weights, paths and alphabet of SEED12 §5. Use
\[
    (L,O,P,Z_d)=(X,Y,C,\partial_{i+d})\quad\text{or}\quad
                  (Y,X,A,\partial_{j-d}).
\]

Let B be the early list on L in SEED14 §2, ending immediately before the first retained tile. The facets have tiles of \(R^3\) tangent vertices separated by six-site gaps, with \(2R\) margins and end strips. Retain the whole b-cells of edge lengths \((b,b,b)\) at least S from a tile rim. All other cells have been filled. Within each retained cell all edges of its two-dimensional boundary and the vertical stems through the penultimate layer are available. The late holes consist of the remaining horizontal edges and terminal vertical jumps. The precise orientation and reveal order of SEED14 may be used throughout. No wall observations in the interior of a retained cell are added.

Define
\[
 M_b(d)=I(B;Z_d\mid P),\qquad N_b(d)=I(L;Z_d\mid B,P).
\]
Gauging along the prefix spanning tree as in SEED14 §9 transforms all early and late chords to the same fixed-root frame. One can then remove the raw tree coordinates without changing the information. Equivalently these costs are the sums of the early and late increments of the actual chain, respectively. By separation in the order \(L,Z_d,O\), with P a fixed function of O,
\[
 \begin{split}
 M_b(d)&=I(B;Z_d)-I(B;P),\\
 N_b(d)&=I(L;Z_d\mid B)-I(L;P\mid B).                              \tag{3}
 \end{split}
\]
The two subtractions are nonnegative, sum to at most the fixed alphabet entropy, and cancel exactly in increments. We first work without P. All entropy comparisons below average over the original Wilson law, including the observed prefixes.

### 2. The comparison model on one tile

Use the open tangential grid of R vertices per side, with forward gradient and curl denoted by \(G_s,D_s\) as in SEED11 §4. Here the subscript denotes spatial operators within the slab. In its product cosine and sine basis let
\[
 k_j=\pi n_j/R,\quad 0\le n_j<R,\quad g_j=-2\sin(k_j/2),\quad
 r=|g|,\quad \omega=2\operatorname{arsinh}(r/2),\quad f=2\sinh\omega.
\]
An edge component occurs only for a positive index in its own direction. Let \(\Pi\) project onto the transverse subspace \(\mathcal T\), perpendicular to g in the active coordinates. Zero index contributes nothing. Use scalar colors for linear operators. With normal time infinite the plane precision on \(\mathcal T\) is f and the squared correlation to the full plane at d is the diagonal operator
\[
      D_d=e^{-2d\omega},\qquad F_d=(I-D_d)^{-1}.
\]
Indeed normal links remove longitudinal differences. The transverse scalar extension has energy \(\sum_t[r^2|a_t|^2+|a_{t+1}-a_t|^2]\). The minimizing extension from zero decays as \(e^{-|t|\omega}\), giving f by summing or taking the jump. Prescribing zero at d instead gives precision \(f F_d\).

For the **initial** hole list E inside this tile, let J inject its link coordinates into tangent edges. Define
\[
 Q=J^*\Pi f\Pi J,\qquad V=f^{1/2}\Pi J Q^{-1/2},\qquad
 W W^*=I-VV^*,                                                     \tag{4}
\]
where W is any isometry onto the indicated complement within \(\mathcal T\). The floor \(Q\succeq c b^{-3}I\) follows from SEED14 (5)–(6) or the vertical face inequality there. In particular V is isometric. A fluctuation at fixed wall and stem readings equals a vector supported in E, up to a gradient. Conversely these vectors preserve the readings. Thus V is exactly the unobserved subspace in the whitened plane. The stem values on a cell carry no additional linear constraints once gradients are allowed. In fact any field zero on the walls and outside retained cells can be made zero on the stems by a gradient with zero potential on all wall vertices. Integrate up each interior column from its bottom and stop before the last jump.

For three independent colors the Gaussian early and late costs on this tile are
\[
 \begin{split}
 m(d)&=-\tfrac32\log\det[W^*(I-D_d)W],\\
 n(d)&=\tfrac32\log\det[V^* F_d V],\\
 m(d)+n(d)&=-\tfrac32\operatorname{tr}_{\mathcal T}\log(I-D_d).     \tag{5}
 \end{split}
\]
The unconditioned whitened covariance is identity. Conditioning on the translated plane replaces it by \(I-D_d\). Projecting onto W gives the first line. The complementary precision conditioned on the early data gives the second, or use the Schur determinant identity in the orthogonal basis \([W,V]\). In particular observing a second wall array at d would generally give a different answer.

### 3. The actual Wilson comparison

Sum over the tiles of L, with each term in (5) using that tile's precise mask. We claim
\[
 \begin{split}
 I(L;Z_d\mid B)&=\sum n(d)+O(s^3 H^{-6}),\\
 I(B;Z_d)&=\sum m(d)+O(s^3 H^{-5}).                                 \tag{6}
 \end{split}
\]
The first error is deliberately smaller. When b is fixed the late one-step cost at \(d\asymp H\) can be of order \(s^3H^{-5}\).

**Finite slabs.** Use the normal coordinate t directed toward \(Z_d\). Write
\[
 f_0=2\sinh\omega\,\tanh((R+1/2)\omega),\qquad
 f_{[d]}=\sinh\omega[\tanh((R+1/2)\omega)+\coth(d\omega)] .
\]
These are the free precision on \([-R,R]\) at zero and the precision with free left endpoint and fixed tangent plane at d, respectively. They follow from SEED11 §4. Write \(Q_0,Q_{[d]}\) for (4)'s Q with these multipliers. For each of the two cases define \(Q_*\) to be the corresponding matrix. Every one has inverse norm at most \(C b^3\) by comparison with \(Q_0\).

Let \(Q_*^D\) be the same hole precision in the pinned prism of SEED14 §3 with lateral vertices \([-1,R]^3\) and normal interval \([-R,R]\) or \([-R,d]\), respectively. Only edges incident to strictly interior vertices may vary. Prescribe zero off E on the tangent plane through zero, including the attachments to the extra lateral boundary. Then
\[
 0\preceq Q_*^D-Q_*,\qquad (Q_*^D-Q_*)_{ee}\le C/S,\qquad
 0\le\log\det Q_*^D-\log\det Q_*\le C b^3 R^3/S.                    \tag{7}
\]
Restriction gives the order. For the diagonal use the centered unit edge argument of SEED14 (11)–(12). For \(Q_0^D\) cut the two-sided infinite extension off at radius \(S/3\) in tangent and normal directions. For \(Q_{[d]}^D\) cut off only laterally and toward negative t, retaining the terminal plane exactly. The uncut squared potential norms are uniformly bounded by the integrability of \(r^{-2}\) in three dimensions. The field cutoff costs \(O(1/S)\). For the lower comparison restrict to the central tangential subbox of side comparable to S. The free left end changes the infinite-left multiplier by at most \(C/R\). For the pinned right end, \(f/(1-e^{-2d\omega})\) times the unit edge's transverse weight has bounded size and derivative bounded by \(C(1+1/|k|)\), uniformly for \(d\ge4\). Thus the centered quadrature in SEED14 §5 again costs \(O(1/S)\). Taking the trace against \(Q_*^{-1}\) gives the determinant bound.

**Both entropies of the same holes.** Let \(\mathcal B\) be B plus exactly the earlier completed tile lists. Let \(\mathcal Z\) be empty or \(Z_d\), respectively. Using differential entropy against probability Haar and \(L_\beta=(3/2)\log\beta+\log(2\pi^2)\), we obtain
\[
 \begin{split}
 \mathfrak h(U_E\mid\mathcal B,\mathcal Z)
  &=-|E| L_\beta+\tfrac32\log\det(2\pi\mathrm e\,Q_*^{-1})
                                  +O(\mathcal E),\\
 \mathcal E &= b^3 R^3/S + b^6 R^{3/2}+\log R.                      \tag{8}
 \end{split}
\]
For the lower bound use the exterior and full forest of the pinned prism as in SEED14 §4. The known plane tree and one pendant, together with the normal spikes at zero and any terminal spikes entering from d, form a boundary-rooted forest. The tile margins exclude other pinned facets also in the inward direction. For the empty reading simply omit the terminal spikes. In either case all earlier readings are exterior, forest or observed nonforest plane links. On good exterior subtract the entropy of the observed nonforest coordinates from the entropy of those coordinates together with E. This uses the shifted Gaussian comparison before averaging their conditional law. The potential used to remove forest fluctuations is zero on the boundary, hence on the entire \(t=0\) plane by the pendant and observed plane tree, giving exactly \((Q_*^D)^{-1}\) per color. The chart error costs \(O(R^{-8})\) by SEED14 (8), including the sixteenth-moment exterior estimate and the bad-event one-link cap. Now use (7). No unknown holes outside this tile need to be declared observed in the upper estimate.

Here is the joint upper estimate with a complete translated plane. For \(\mathcal Z=Z_d\) retain from the conditioning only the known internal tangent edges at zero and the full translated tangent tile at d. Pick the observed shallow plane tree at zero as in SEED14 and a shallow tree at d, each rooted at corresponding vertices. In their respective tree gauges write \(z_0,z_d\) for the plane arrays of scaled shortest edge logs. In the following calculation align the second array with the first by the straight normal transporter between roots, quantized to mesh \(R^{-10}\) as in SEED11 (14). The resulting second array is \(\widetilde z_d\). The quantized label costs at most \(C\log R\) in entropy and is retained until the known shift below is made.

For the stacked array \(\mathbf z=(z_0,\widetilde z_d)\), let \(\mathbf D\) act by \(D_s\) on each plane. Let \(\mathbf C\) compress the open curl projection on \([-R,d+R]\) to all tangent face rows at zero and d. Then
\[
 E[(\mathbf D\mathbf z)(\mathbf D\mathbf z)^*]
            \preceq\mathbf C\otimes I_3+W_+,\qquad
             W_+\succeq0,\quad \operatorname{tr} W_+\le C R^{-1/2}. \tag{9}
\]
Indeed for exactly aligned face logs join the two trees along the transporter and extend to the boundary of the larger box as in SEED11 (13). That argument allows dependent face rows. The lower matrix error \(C R^{-6}I\) and total trace excess \(O(R^{-1/2})\) give the positive correction by restriction to the open slab. Replacing each plane's face logs by sums of tree-gauged edge logs costs \(O(R^7/\sqrt\beta)\) in trace norm as in SEED14 (9), on both planes together. Quantization rotates the second array by at most \(C R^{-10}\) relative to the exact one. Its trace-norm cost on the joint moment is \(O(R^{-7})\) by the \(O(R^3)\) total second moment. All these estimates use unconditional moments. For empty \(\mathcal Z\) take just the first plane in \([-R,R]\) as in SEED14.

Let \(D_s^\dagger\) be the inverse of curl from its range to transverse potentials, zero on the orthogonal complement. Its norm is \(O(R)\). On transverse modes set
\[
 K_d=\frac{\cosh((R+1/2)\omega)}{\cosh((R+d+1/2)\omega)} .
\]
In the open comparison the plane-zero transverse potential minus \(K_d\) times the translated one has covariance \(1/f_{[d]}\) on each mode. This follows by minimizing the scalar energy to the left of d at fixed terminal value, then taking the free-left, fixed-right covariance. Thus the map
\[
  T=Q_{[d]}^{-1} J^* f_{[d]}\,
                   [D_s^\dagger,\ -K_d D_s^\dagger]
\]
satisfies \(T\mathbf C T^*=Q_{[d]}^{-1}\), with norm at most \(C b^3 R\). Moreover \(T\mathbf D\mathbf z\) equals the hole coordinates of \(z_0\) plus a shift known from the retained edges and quantized label. Indeed \(D_s^\dagger D_s=\Pi\), so the coefficient on those coordinates is identity. With empty \(\mathcal Z\) omit the second column and use \(Q_0,f_0\).

The conditional entropy in scaled Euclidean logs is unchanged by this shift at given readings. Drop those readings after the shift, using (9) and Gaussian maximum entropy. The positive trace correction costs \(C b^6R^{3/2}\) because the unperturbed covariance is bounded below by \(I/16\) by the curl norm. The tree gauge at zero uses only retained readings, and the scaled Haar log Jacobian is at most \(-L_\beta\) per link. Including the discrete label cost proves the upper side of (8). In particular the unknown transporter has not been given to the predictor at zero cost.

**Subtracting on the original surface.** The difference of the two entropies in (8) is
\(\tfrac32(\log\det Q_{[d]}-\log\det Q_0)+O(\mathcal E)\).
Replacing the two multipliers by \(f F_d\) and f costs \(O(1)\) per tile in log determinant. Their per-mode absolute log changes are bounded by \(C[-\log(1-e^{-2R\omega})]\), summable to \(O(1)\) over the nonzero open indices by grouping at fixed maximum index. This bound survives compression. Indeed the determinant of a fixed full-column-rank map against a diagonal form is a sum of products of the diagonal values with nonnegative squared-minor coefficients by Cauchy–Binet. Each product changes by at most the exponential of the sum of absolute log changes, in either direction. Hence the tile difference is \(n(d)+O(\mathcal E)\). As
\[
        \mathcal E/R^3\le C(b^3/S+b^6 R^{-3/2}+R^{-3}\log R)
                              \le C H^{-6},
\]
the chain rule proves the first line of (6).

For the other line subtract from the full information **once**. With m now denoting the cube side of L, the SEED11 estimate is
\[
 I(L;Z_d)=4m^3G(d)+O(s^3 H^{-5})
        =\sum_{\rm tiles} [m(d)+n(d)]+O(s^3 H^{-5}),              \tag{10}
\]
where \(G(d)=6\int-\log(1-e^{-2d\omega})\,d^3k/(2\pi)^3\) on the full Brillouin zone. In the last sum \(m(d)\) denotes the function in (5). The second equality uses SEED11 (20), (5) here, and the count of **whole tiles**, with relative error \(O(1/R+R/s)\). All completed interior strips belong to the observed side of (4) and are included in each determinant.

For clarity, the first equality for \(L=X\) is SEED11 (3). For \(L=Y\) the same estimates apply as follows. Tile the larger facets with these same gaps and \(2R\) margins, so each translated tile lies strictly inside its inward facet for every \(d\le H\). The omitted rank and the error in the area count are still \(O(s^3/R+R s^2)\). For the *total* entropy proof one may use the SEED10 §2 square coordinates on each full tile independent of the chosen b-cell orientation. The gauge of the skeleton after removing tile vertices fixes \(Z_d\) by separation, and residual trees and chords obey the same cap estimate. In the prisms of SEED11 (9) direct t inward. The terminal links entering the free part, if present, are disjoint spikes into \(d-1\) and enter the forest. The translated tangent tree and its joining path have the same length estimates. The relative facet signs only reverse the parametrization of normal links. Bulk action, moments, lateral projections and the open mode calculation in SEED11 §§3–5 are unchanged. This verifies (10) also in that orientation. Subtracting the first line of (6) proves the second. No conditioning on the interior links has been added to the early prefix.

### 4. Upper bounds on the two parts of (5)

Write \(P_W=WW^*\), and use separated real sine and cosine products with an orthonormal basis of transverse polarizations at each fixed spatial index. For a unit mode v of frequency r, the projection obeys the variational formula
\[
 \begin{split}
 \langle v,P_W v\rangle
 &=\min_x \|v-f^{1/2}\Pi Jx\|^2\\
 &\le f(r)^{-1}\sum_{\text{slab faces}} |\operatorname{curl} a|^2, \tag{11}
 \end{split}
\]
whenever the tangent value of the trial field a at zero agrees with v on the observed links modulo a gradient. Here \(f(r)\) means the multiplier at this mode. The second line follows by first minimizing the slab extension energy and scaling the plane data. The infinite normal direction uses square-summable trials. In particular stems may be corrected as in §2.

Use \(l=\min(b,d)\) and \(u=\max(1,\lfloor l/8\rfloor)\). For each coordinate i let \(\mathcal W_i\) be the locations in that coordinate of the b-grid walls. In the tile interior these are spaced exactly b. Extend this arithmetic progression outside the tile as needed, since the completed rim will have a separate cutoff. Set
\[
 \eta_i(x_i,t)=
  \left[1-\frac{\log(1+\operatorname{dist}(x_i,\mathcal W_i)+|t|)}
                     {\log(1+u)}\right]_+ .
\]
Let \(\eta_0\) equal one within \(2S\) of the tile rim, decay linearly to zero over the next S sites and be independent of t. Use
\[
 \chi=1-(1-\eta_0)\prod_{i=1}^3(1-\eta_i),\qquad
                a_t=e^{-r|t|}\chi(\cdot,t)v,
\]
taking each multiplier at the edge anchor and setting normal components to zero. At zero it matches the observed wall links and every completed strip. Within retained cells the discrepancies on stems are removable by gradients, since the top jumps are free.

For later use, the following energy bound also applies to a single component of v multiplied by \(1-\chi\), with any subset of the three wall cutoffs included:
\[
 \begin{split}
 E_{\chi v}
   &\le C\left[
       \frac{1}{b\log(2l)}
      +r\left(\frac{l}{b\log^2(2l)}+\frac SR\right)
      +\frac1{rRS}\right],\\
 E_{(1-\chi)v_j}
   &\le C\left[\frac{1}{b\log(2l)}+r+\frac1{rRS}\right].            \tag{12}
 \end{split}
\]
Here E with a field subscript denotes squared curl energy of that extension. In the first line the cutoffs must match the data as specified for (11).

To check the bounds, each single wall cutoff has squared sum along its coordinate at fixed t at most \(C l/\log^2(2l)\) per wall. This follows by summing \(\log^2((1+u)/(1+j))\) for \(0\le j\le u\), which costs \(O(1+u)\) by integral comparison. On the coordinate-time plane at distance j there are \(O(j+1)\) differences per wall, each at most \(C/[(j+1)\log(2l)]\), giving \(C/\log(2l)\) summed squares per wall. Nearest-wall changes obey the same bound. There are \(O(R/b)\) walls. The rim cutoff has spatial mean square \(O(S/R)\) and mean squared differences \(O(1/(RS))\). Products of these bounded cutoffs use at most four terms in the difference rule. Each mode component has sup norm at most \(C R^{-3/2}\) and spatial differences at most \(C r R^{-3/2}\) where the component occurs in a face. The envelope \(e^{-r|t|}\) has squared sum \(O(1/r)\) and squared difference sum \(O(r)\). Applying the product rule gives (12), using just one for the bound on the complementary cutoff's mean square.

For the early determinant apply scalar Jensen to \(-\log\) in orthonormal eigenvectors of \(W^*(I-D_d)W\). Then
\[
  m(d)\le\tfrac32\operatorname{tr}P_W[-\log(I-D_d)] .
\]
The trace uses the diagonal projections (11). For \(p=0,1,2\),
\[
 \sum_{\rm modes} r^{-p}[-\log(1-e^{-2d\omega})]
                                  \le C R^3 d^{p-3}.                \tag{13}
\]
Indeed group at maximum index \(h\ge1\), with \(O(h^2)\) modes, \(r\asymp\omega\asymp h/R\). Expand the logarithm into positive exponentials and sum the geometric moments of degrees \(2-p\). The remaining series is bounded by \(C\sum_{j\ge1} j^{p-4}\). Combining (11)–(13), \(f\asymp r\) and the trivial norm bound one gives
\[
 m(d)\le C(R/d)^3
  \min\left(1,\frac{d}{b\log(2l)}+\frac{l}{b\log^2(2l)}
                              +\frac SR+\frac{d^2}{RS}\right)
       \le C(R/d)^3 p_b(d).                                         \tag{14}
\]
In particular \(S/R=1/H\) is within the claimed cost also for \(b=H\) and small d.

For the late determinant use \(\log(1+x)\le x\), giving \(n(d)\le(3/2)\operatorname{tr} VV^*(F_d-I)\). The transverse wall estimate SEED14 (14) gives
\[
                  \|f^{-1/2}V\|^2=\|\Pi J Q^{-1/2}\|^2
                                \le C b\log(2b).
\]
Indeed (14) there uses \(Q_0\preceq Q\). Summing \(f/(e^{2d\omega}-1)\) costs \(O(R^3/d^4)\) by the same shell count. For \(b\le d\) this and the full trace in (5) give
\(n(d)\le C(R/d)^3[1-p_b(d)]\). For \(b>d\), \(1-p_b(d)\) is bounded below by an absolute constant, so the full trace alone gives the same conclusion.

### 5. Lower bounds from a band of transverse slab modes

Here “transverse” refers to the scalar curl quotient on the tile. We use wavelengths comparable to d, which is still microscopic. Take \(M=\lfloor R/(8d)\rfloor\) and the indices
\[
      0\le n_1\le M,\qquad M\le n_2,n_3\le 2M .
\]
Use one unit polarization per index, proportional to \((0,-g_3,g_2)\) in the active coordinate basis. Thus \(r\asymp\omega\asymp 1/d\), and both nonzero polarization entries have size bounded below. This band has \(\asymp(R/d)^3\) modes. The two band averages satisfy
\[
 \begin{split}
 \operatorname{avg}_v\langle v,P_W v\rangle &\ge c p_b(d),\\
 \operatorname{avg}_v\langle v,V(V^*F_d V)^{-1}V^*v\rangle
                                           &\ge c[1-p_b(d)].        \tag{15}
 \end{split}
\]

**Sampling a family of observed walls.** Fix \(n_2,n_3\) and use the above polarization for every index in the first coordinate. Denote the normalized real vertex cosines there by \(\varphi_n\), \(0\le n<R\). Let \(\mathcal W\) be the b-grid positions along coordinate 1 in the middle half of this tile. There are \(\asymp R/b\) such positions. Each complete wall there supplies every tangent 23-curl at that position. This includes walls crossing the completed strips. Transforming in the other two coordinates and dividing by \(\sqrt{g_2^2+g_3^2}\) gives the scalar potential in exactly this polarization, evaluated at that wall. These observations annihilate gradients and holes. Thus in whitened coordinates the rows of
\[
   T_{x,n}=\varphi_n(x)/\sqrt{f_n},\qquad x\in\mathcal W,
\]
belong to the subspace of W. The frequencies in \(f_n\) include the fixed \(n_2,n_3\). No comparison across independently rotated wall frames is needed, since the Wilson-to-linear comparison has already used the single connected observed tree.

For any scalar line profile y,
\[
 \sum_{x\in\mathcal W}|y_x|^2
 \le C\left[l^{-1}\|y\|^2+
           \log(2l)\sum_n f_n|\widehat y_n|^2\right].               \tag{16}
\]
Use disjoint intervals of l vertices starting at the sampled walls. The mean in each interval costs its squared norm divided by l. By the normalized cosine bound and Cauchy, the squared deviation at the first vertex costs \(C\log(2l)\) times the interval extension energy. In detail the nonconstant multipliers \(2\sinh\omega\) for a free l-vertex line are at least \(c n/l\), so the sum of squared endpoint basis values divided by the multipliers is at most \(C\sum_{n=1}^{l-1}1/n\). The sum of interval energies does not exceed the whole-line extension energy. Drop crossing edges of a scalar infinite-normal extension and then minimize independently on each interval. The whole-line multiplier without \(g_2,g_3\) is at most \(f_n\) by monotonicity. For a constant along the 1-line the infimum at zero frequency is zero, by arbitrary slow tapering. This proves (16).

Since \(f_n\ge c/d\), (16) gives \(\|T\|^2\le C[d/l+\log(2l)]\). Therefore
\[
 \langle v_n,P_W v_n\rangle\ge
    \frac{\sum_{x\in\mathcal W}|\varphi_n(x)|^2}
         {C f_n [d/l+\log(2l)]}.
\]
At every x the average of \(|\varphi_n(x)|^2\) over \(0\le n\le M\) is at least \(c/R\). One proof uses the nonnegative Fejér sum at twice the cosine angle, weighting \(\cos^2(n\theta)\) by \(1-n/(M+1)\) and then dropping weights. Hence the band average is at least \(c d/[b(d/l+\log(2l))]\). For \(b\le d\) this is \(c p_b(d)\), and for \(b>d\) the same bound follows since \(d/l=1\) and \(\log(2d)\ge1\). This proves the first line of (15).

**Testing the complementary space.** For a mode v in the band let a have only its second component, equal on the plane to
\[
               a_2=(1-\eta_0)(1-\eta_1)(1-\eta_3) v_2
\]
with the cutoffs of §4 evaluated at zero. This is zero on the observed walls. A direction-2 edge lies in a wall only for a wall coordinate 1 or 3. Links normal to the 2-wall can include stems and terminal jumps if direction 2 is vertical. The corrections of §2 absorb all stems. Every edge outside the retained cells is covered by the fully suppressed rim or a wall. Consequently \(f^{1/2}\Pi a\) belongs to the range of V. By the variational formula for the inverse on this range,
\[
 \langle v,V(V^*F_d V)^{-1}V^*v\rangle
     \ge \frac{ f(r)|\langle v,a\rangle|^2}
              {\langle\Pi a, f F_d\Pi a\rangle},
\]
with zero trial interpreted as zero. Since \(f F_d\le f+C/d\), (12) and \(\|a\|\le1\) bound the denominator by \(C[1/d+1/(b\log(2l))]\). The last term in (12) fits since \(d^2\le RS\).

The band average of \(\langle v,a\rangle\) is bounded below by an absolute positive constant. In the middle half of each of coordinates 1 and 3 take sites at distance at least u from the grid. These have positive density uniformly in b, including \(b=2,\ u=1\). Restrict also to the middle half in coordinate 2. There the cutoff product is one. The average squared normalized mode value in each coordinate is at least \(c/R\) on these sites. For the second and third coordinates sum squared sines or cosines over \(M,\ldots,2M\). The doubled-angle exponential sum is bounded uniformly since the coordinate is in the middle half, and the constant term grows linearly in M. The first coordinate follows as above. The squared polarization component in direction 2 is bounded below. Multiplying and summing over the retained sites gives the assertion. Cauchy now bounds the average squared overlap below as well. The ratio of \(1/d\) to \(1/d+1/(b\log(2l))\) is \(1-p_b(d)\), proving (15).

### 6. One layer at a time

For a decrease of d-dependent information write \(\Delta h=h(d)-h(d+1)\). For any \(0<A\preceq B\),
\(\log\det B-\log\det A\ge\operatorname{tr}B^{-1}(B-A)\)
by scalar comparison on \(B^{-1/2}AB^{-1/2}\). In (5) this gives
\[
 \begin{split}
 \Delta m &\ge \tfrac32\operatorname{tr} P_W (D_d-D_{d+1}),\\
 \Delta n &\ge \tfrac32\operatorname{tr}
       [V(V^* F_d V)^{-1}V^*(F_d-F_{d+1})].                        \tag{17}
 \end{split}
\]
In the first line the inverse at \(d+1\) dominates identity. Each multiplier difference on the band is at least \(c/d\), by \(d\omega\asymp 1\). Off the band the contributions are nonnegative. Thus (15) gives the two lower bounds for the differences on each tile with s replaced by R. The lower bounds on the costs themselves follow by comparing to the limit at infinite separation in the slab instead of \(d+1\). The corresponding diagonal differences on the band are then bounded below by an absolute constant.

For the upper bounds on differences, both m and n are decreasing convex functions of real d in the comparison model. For m, \(W^*(I-D_d)W\) is increasing and concave in the matrix order. Apply decreasing convex negative log determinant, or differentiate twice under the trace. For n, Cauchy–Binet gives the log of a positive weighted sum of exponentials of sums of the convex functions \(-\log(1-e^{-2d\omega})\). Convexity follows by Hölder. Consequently
\[
          0\le \Delta h\le 2 h(d/2)/d\qquad (h=m,n).
\]
The upper estimates of §4 work unchanged at real \(d/2\ge2\), taking \(l=\min(b,d/2)\) in the cutoff construction. Both fractions at half separation are comparable to their values at d. This proves matching upper bounds at one step.

The number of tiles is comparable to \(s^3/R^3\). For \(4\le d\le H\) the early one-step scale divided by \(s^3\) is at least \(c H^{-4}/\log(2H)\), since \(d+b\log(2l)\le C H\log(2H)\). The late one-step scale is at least \(c H^{-5}\) since \(b\log(2l)\) is bounded below. Hence **both** errors in (6) are smaller than the respective differences, even after paying twice. Equation (3) restores the fixed label at a bounded cost for the levels and no cost for the differences. This proves (2).

### 7. What is controlled at full separation

At \(d=j-i\) take \(Z_d=O\) for either direction, using the information definitions of §1. The estimates of (2) stop at H. Separation and (3) give
\[
 \begin{split}
 I(B;O\mid P)&\le C(s/H)^3\,\frac{H}{H+b\log(2b)},\\
 I(L;O\mid B,P)&\le C(s/H)^3\,\frac{b\log(2b)}{H+b\log(2b)}.        \tag{18}
 \end{split}
\]
The same inequalities hold with a constant opposite label. For the enlarged physical channels of SEED14 (19), for example,
\[
 \begin{split}
 0\le I((B_X,A);(B_Y,C))-I(A;C)
    &\le I(B_X;Y)+\mathsf H(A)-I(A;C)\\
    &\le C(s/H)^3\,\frac{H}{H+b\log(2b)}+\mathsf H(A),              \tag{19}
 \end{split}
\]
where \(\mathsf H\) is discrete entropy. Use data processing to the full Y and then expose A after \(B_X\). The analogous estimate holds on interchanging sides. The first term on the last line uses the constant-pin application. Conditioning a prediction on a correlated **same-side** label can increase its information, so no label-independence assumption is implicit in this step.

### 8. A limitation on normalized propagation estimates

Take \(b=H\) and write \(\mathcal I(d)=I(L;Z_d\mid P)\). Then (2) gives
\[
 \frac{M_H(H)}{M_H(4)}\asymp\frac1{H^2\log H},\qquad
 \frac{\mathcal I(H)}{\mathcal I(4)}\asymp\frac1{H^3},\qquad
 \frac{M_H(H)/M_H(4)}{\mathcal I(H)/\mathcal I(4)}
                    \asymp\frac H{\log H}.                         \tag{20}
\]
Both numerator and denominator of each survival fraction use the same prefix at that H. Thus a constant multiple of the full survival fraction cannot upper-bound the wall survival fraction uniformly in this window. This obstruction holds in the actual Wilson law with the fixed opposite label. The absolute information of the early reading remains below the full information at each individual width. For comparison, at \(b=2\) the late fraction obeys \(N_2(H)/N_2(4)\asymp H^{-4}\). This last comparison uses a different choice of the grid for both widths.

## Not done / not checked

**GAP:** At \(b=H\) the order \(1/\log H\) fraction for the early list at width H is sharp in this comparison. At full separation it is only an upper bound relative to the microscopic total. The second term of (18) then allows almost the whole microscopic scale. At smaller b the allocation changes, while the sum of the two upper scales stays of order \((s/H)^3\). There is no absolute physical saving from adding these two bounds. Even the one-step lower bounds are consistent with the massless benchmark.

At fixed physical size take \(s=\lceil L_{\rm phys}/a_{\rm mesh}\rceil\), with the exact issued fit required by SEED2. H can grow as allowed jointly by (1) at each index. The information comparisons keep the same skins and labels at that index. Passing to the physical seed still needs joint control in the prescribed order, for example eventual cutoff success at frequently returned outer indices, with the other masks and the matching, parity, reconstruction and divergence assumptions. No continuum mass gap is inferred.

## Resume here

The projected formula (5) gives a benchmark for the **same** early and late experiments, including when one changes the width without changing the grid. An infrared argument has to improve the prediction at widths beyond (1) for both parts or pay their common signed contribution directly. In particular a test that keeps only the walls at both ends can lose information twice. The test in §5 uses observed walls on one side and the whole translated plane on the other.
