# YM-SEED16. Two Wilson wall readings and the cost of the second projection

## Result

At the single separation \(d=H\) compare the early wall prefix on one skin against the full opposite skin, then against its early wall prefix. Use the aligned masks of §1. Put
\[
 R=H^{10},\qquad S=H^9,\qquad
 s\ge(10R)^4,\qquad \beta\ge(10R)^{80},\qquad
 2\le b\le H,\quad B_*=b\log(2b),\quad p=\frac H{H+B_*}.            \tag{1}
\]
H is a sufficiently large integer, b an integer cell width. On the actual unselected periodic SU(2) law, let \(B_0,B_1\) be the two prefixes, \(X,Z\) the corresponding full skins, and C the original label on a farther skin. Then, with absolute positive comparison constants,
\[
 \boxed{\begin{aligned}
 I(B_0;Z\mid C)&\asymp (s/H)^3p,\\
 I(B_0;B_1\mid C)&\asymp (s/H)^3p^2,\\
 I(B_0;Z\mid B_1,C)&\asymp (s/H)^3p(1-p).
 \end{aligned}}                                                     \tag{2}
\]
The last line is the exact difference of the first two quantities. It needs its own lower bound when p approaches one. The same estimates hold with the label omitted.

At \(b=H\) the second projection retains a fraction of order \(1/\log H\) of the one-full-side information. At fixed b it loses a fraction of order \(1/H\). The results compare the same two surfaces and the same Wilson coupling throughout. They quantify a short-distance obstruction to identifying a compressed experiment with the full prediction problem.

## Labels

**Conjectured** pending independent paper review. **Source-claims** for the Wilson inputs of SEED10–15, including SEED4 (6) and the pointwise bulk-action estimate R161b (1). Three parallel same-family readers contributed the joint entropy reduction, the coherent extension and the two regimes of the projection loss. Paper only.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
git show 9078f8493:"$N/YM-SEED15-walls.md" | grep -n '^###'
git show 9078f8493:"$N/YM-SEED10-decrement.md" | sed -n '86,112p'
git show 9078f8493:"$N/YM-SEED11-propagated.md" | grep -n '^###'
~~~

### 1. Geometry and exact loss

Use the \(4s,8s,8s,8s\) torus with density proportional to
\(\exp[-\beta\sum_f(1-\operatorname{ReTr}U_f/2)]\) against product probability Haar. Let \(\partial_k\) contain the positive links anchored on the one-anchor boundary of \([-k,s-1+k]^4\). Here
\[
 X=\partial_i,\quad Z=\partial_{i+H},\quad Y=\partial_j,\qquad
 i=\lfloor s/4\rfloor,\quad j=\lceil3s/4\rceil .
\]
Use \(C=C(Y)\), the original rounded flux label of SEED12 §5 with fixed alphabet. Z is a nearer skin. C stays at Y.

Keep the SEED14 §2 prefix on X used in SEED15. In each facet there are Cartesian arrays of disjoint \(R^3\)-vertex tiles separated by six-site gaps, with margins \(2R\) plus end strips. Whole b-cells at least S from the tile rim have all walls and vertical stems read, with their internal horizontal edges and terminal jumps left unread. All excluded cells are complete. The extra one-anchor links are also read, with any multiple attachments handled at the rims. Stop before reading the first retained tile list. This gives \(B_0\).

For \(B_1\), translate every tile outward normally by H. Complete the extra outer strips before the retained tile lists. Take the same b-grid in common tangent coordinates and the same vertical direction in each paired facet. If \(b\mid H\) this is the ordinary grid from the outer lower corner. Otherwise start each outer coordinate with an interval of length \(H\bmod b\), then use b-intervals and a possible final short one. This choice aligns the internal walls in all three tangent coordinates of each paired facet. The added initial interval lies in a completed strip. The coarse rectangle sweeps and last fans of SEED14 work for any positive interval lengths, so both prefixes are reachable. The two surfaces have identical internal observed tile graphs in their paired local coordinates. No claim about arbitrarily shifted grids is needed.

The quantities of interest are
\[
 M=I(B_0;Z),\qquad J=I(B_0;B_1),\qquad
                       L=I(B_0;Z\mid B_1)=M-J .                    \tag{3}
\]
Adding C as conditioning changes each by at most \(\mathsf H(C)=O(1)\), by the chain rule in the two orders. More specifically, shielding at Z gives
\(I(B_0;Z\mid C)=M-I(B_0;C)\) and
\(I(B_0;Z\mid B_1,C)=L-I(B_0;C\mid B_1)\).
One cannot in general make the first subtraction for J since \(B_1\) need not shield. All three scales in (2) diverge in (1), so the bounded corrections suffice.

### 2. A common Gaussian benchmark

Use the open R-vertex tangent grid in each tile. Follow the scalar frequency convention of SEED15 §2. For \(k_i=\pi n_i/R,\ 0\le n_i<R\), put
\[
 g_i=-2\sin(k_i/2),\qquad r=|g|,\qquad
 \omega=2\operatorname{arsinh}(r/2),\qquad f=2\sinh\omega,\qquad
                             T=e^{-H\omega}.
\]
Use real product vertex cosines and edge sines. The transverse space \(\mathcal T\) consists of the active components orthogonal to g at each index, with projection \(\Pi\). No zero frequency remains. In the linear curl model with infinite normal direction each plane has transverse covariance \(f^{-1}\), with cross covariance \(f^{-1}T\). For the injection D of the unread links at zero, let V be an orthonormal basis matrix of the range of \(f^{1/2}\Pi D\), and W an orthonormal basis matrix of its complement in \(\mathcal T\). Write
\[
                P=WW^*,\qquad Q=VV^*=I-P .
\]
This is the same decomposition on both planes. Indeed a tangent field is unobserved if its values on observed links can be removed by a vertex gradient. After whitening this is exactly the range of V. Integrating out the unread coordinates leaves the W observation. Stems through the penultimate layer can be set to zero by a gradient supported on cell interior vertices because the terminal jumps are unread.

In three independent colors the tile costs for one and two projected sides and their difference are
\[
 \begin{split}
 m&=-\tfrac32\log\det(I-W^*T^2 W),\\
 j_2&=-\tfrac32\log\det(I-(W^*T W)^2),\\
 \ell&=m-j_2 .
 \end{split}                                                        \tag{4}
\]
For the first determinant the opposite plane is complete. In the second, whitening the two marginal observations gives the symmetric cross matrix \(W^*TW\). Both assertions follow from the two-by-two block covariance determinant. Denote \(N_0=(R/H)^3\). We will prove
\[
              j_2\asymp N_0 p^2,\qquad \ell\asymp N_0 p(1-p).       \tag{5}
\]

### 3. Joint comparison for the original Wilson prefixes

At the actual masks,
\[
    M=\sum_{\rm tiles}m+O(s^3H^{-5}),\qquad
    J=\sum_{\rm tiles}j_2+O(s^3H^{-6}).                             \tag{6}
\]
The first assertion is SEED15 (6) without the label. We detail the second.

**Coordinates and residual ranks.** On each tile the cycle rank of all tangent links is \(p_0=3R^2(R-1)-R^3+1\).
After deleting the hole list E it is \(q=p_0-|E|\), because an observed spanning tree remains. Write \(r_{\rm skin}\) for the cycle rank of the full skin X or Z and N for the common tile count. The remaining rank outside the local observations on each side is
\[
             a_{\rm skin}=r_{\rm skin}-N p_0=O(s^3/R+R s^2).
\]
Indeed the same \(\sum |E|\) is removed from the total and the internal ranks. The prefix graphs remain connected and span all original vertices. The extra outer strip is \(O(R+H)\) wide, included in this estimate.

For each tile choose a shallow observed tree of depth \(O(R)\) as in SEED14 §4. Root it at the lower tile corner. Its q other observed links in that tree gauge are the local Haar coordinates. For a paired reading take the two respective arrays. Use \(\mathfrak h\) for entropy against probability Haar and \(L_\beta=(3/2)\log\beta+\log(2\pi^2)\).

For an upper estimate on either prefix entropy or their joint entropy, use these local coordinates together with the residual fresh squares of SEED10 §2. They are independent Haar under the reference product law. To verify this start from the full-skin reference list of SEED10 (8), with its designated extrusion directions solely for this coordinate argument. All vertical tile squares in that construction and the perpendicular bottom squares are local. Every residual square lies outside the deep tile interior or meets only the rim, so it uses no hole. Use no transport paths for residual squares. In the full tile the old framed square list reconstructs the old tree-gauged links by triangular inversion. Changing to the new tree fixing the same root and discarding the holes is a function of that list. Under reference Haar the observed nonforest entries after this change are independent Haar by conditioning on the new tree. Hence they are jointly independent of the other tiles and residual products under the reference. Both skin lists also use disjoint links. Data processing and subadditivity therefore give the sum of local entropies, paired for the joint list, plus \((-L_\beta+C_0)\) per residual rank as an upper bound. Here and below \(C_0\) denotes a numerical bound. The single-square estimate is SEED10 (6)–(8). No Wilson independence is used.

For the lower estimate first expose a skeleton tree on each surface after deleting tile vertex sets, with one pendant per tile to the chosen corner. As in SEED11, postpone normal spikes and leaves at deleted vertices. The two skeletons with pendants are jointly Haar by disjoint vertex gauges. Process the observed internal edges tilewise, paired in the joint calculation. For each local entropy condition further on the exterior of the pinned prism and on the forest as detailed below. Prior readings inside the free edges are just the respective pendants. The plane trees have zero Haar entropy given exterior and pendants by interior gauges, so for the other observed edges one can condition on the completed forest. Extend to remaining vertices by tree edges before the residual chords, which cost at least \(-L_\beta-C_0\) each by the one-link cap. In particular no omitted rank incurs an uncanceled \(\log\beta\).

**Local coordinates after marginalization.** Set \(D_0=H^2\). Use normal range \([-D_0,H+D_0]\) for the joint term and \([-D_0,D_0]\) centered at the reading for each singleton. The pinned prism has tangent vertices \([-1,R]^3\) and free edges incident to at least one strictly interior vertex. The open comparison has R tangent vertices per side and all internal edges free. The margin excludes perpendicular facets. Take all tangent curl rows on the measured planes. Denote by \(C^D,C^F\) the respective scalar compressions of the full curl projections to these rows. Their common support space \(\mathcal U\) is the direct sum of the tangent curl ranges. Indeed all plane tangent columns are allowed. On this space both satisfy
\[
                    cR^{-2}I\preceq C^D,\ C^F\preceq I,             \tag{7}
\]
with both bounds applying to each. The curl norm is at most four, hence its range projection dominates the curl times its adjoint divided by 16. Keep the columns of the measured planes and use the open mode multipliers \(r\ge c/R\) on the range.

Let F be the linear map from plane curls to the observed nonforest entries in the tree gauge, using a direct sum for paired planes. Set F zero on \(\mathcal U^\perp\). The map exists since on the open plane a curl determines the potential modulo gradients. Removing the tree values gives a unique representative. It has full row rank by taking arbitrary values on the chosen chords in a tree-zero potential and zero on other edges. In particular F imposes no constraints on unread entries of a random sample.

For t scalar rows of F, the two local comparison entropies have main terms
\[
 \mathcal D(C_*)=-t L_\beta+\tfrac{3t}{2}\log(2\pi\mathrm e)
                          +\tfrac32\log\det(F C_* F^*) .             \tag{8}
\]
For the lower comparison include the two observed trees and pendants in the forest with **distinct** boundary roots. Complete to the boundary by shortest paths. One does not join the two trees by a transporter in this lower comparison. Conditional on exterior and forest, gauge removal and the shifted Gaussian comparison of SEED10 §3 give at least \(\mathcal D(C^D)-O(1)\) after averaging. To check the covariance, linear forest removal is a gradient vanishing on the boundary, so the curl range is unchanged. The two tangent tree gauges are zero in these coordinates. Thus the scalar covariance of the selected linear logs is \(FC^DF^*\). The Gaussian is marginalized over all unobserved coordinates, including the holes. Separate fixed root rotations preserve the determinant. All boundary paths and tree depths are \(O(R)\), and the same good-chart and tail errors apply as in SEED14 §4. On the exceptional exterior each observed chord still pays \(-L_\beta-C_0\). The remaining Gaussian term in (8) is bounded above by \(O(t\log R)\), since a tree path of length \(O(R)\) can be integrated from a potential recovered by the tangent curl inverse of norm \(O(R)\). Hence F has at most polynomial norm and the exceptional cost fits the stated error.

For the upper comparison use scaled shortest edge logs in the two observed tree gauges. Align the second frame with the first by the quantized straight transporter of mesh \(R^{-10}\). Record its label, costing \(O(\log R)\) in entropy. For a singleton omit this step. On the arrays of tangent curls of the edge logs, the uncentered moment bound (9) in SEED15 gives \(C^F\otimes I_3\) plus a positive error of trace \(O(R^{-1/2})\). Indeed the larger comparison box in that argument contains the present open slab, with all measured faces deep in its interior. Restriction only increases the open projection form. The observed tree entries are zero, so F on these *linear* curls gives exactly the selected scaled edge logs, including the conjugation in the paired case. By (7)
\[
             \|(F C^F F^*)^{-1/2}F\|\le C_0 R.
\]
Gaussian maximum entropy and the scaled Haar Jacobian therefore bound the local entropy above by \(\mathcal D(C^F)+O(R^{3/2}+\log R)\). This estimate does not charge a separate tree inverse norm for each row.

**Comparison with the infinite normal line.** Replace the pinned prism by the slab on the R-grid with zero tangent values at the two normal endpoints and free normal links. As in SEED11 (15), restriction and the reverse extension after zeroing rim-incident tangents and rim normal links show a positive projection difference of rank \(O(R^2 D_0)\). Equation (7) and the common upper bound I on \(\mathcal U\) limit its log determinant effect after F to \(O(R^2 D_0\log R)\). In particular the relative eigenvalue bound follows before applying F and persists by congruence.

Between the zero-endpoint and free-endpoint open grids lies the infinite-normal covariance on the plane curl ranges, by extension and restriction of potentials. For any two ordered positive covariances the log determinant ratio after a fixed full-row-rank compression is at most the original ratio. Complete the rows to a basis and use the order of the complementary Schur covariances by minimization. On the full tangent curl ranges SEED11 §4 gives log ratios to infinite normal extent bounded by
\(C_0\sum_{\rm modes}[-\log(1-e^{-2D_0\omega})]=O((R/D_0)^3)\).
For two readings factor the determinant into the variance at H and the conditional variance at zero, retaining the identical \(1-e^{-2H\omega}\) factor in every case. All other endpoint corrections have distance at least \(D_0\). This explains why a possibly poorly conditioned F need not amplify the endpoint errors.

Finally subtract joint entropy from the two marginal entropies. All \(-L_\beta\) and universal Gaussian normalization terms cancel. In (8) for infinite normal extent the whitened range of the observed map is precisely W by §2. Thus the difference is \(j_2\) per tile. The absolute error divided by \(s^3\) is at most
\[
 C_0\big(R^{-1}+R/s+R^{-3/2}+D_0\log R/R+D_0^{-3}\big)
                                                        =O(H^{-6}).
\]
This proves the second assertion of (6) with the original prefixes.

### 4. Controlling superpositions on a frequency shell

For a dyadic shell \(\rho\le r<2\rho\) let U be its orthogonal projection. The same estimates hold for a fixed-ratio shell \(\rho\le r\le C_1\rho\), allowing constants depending on \(C_1\). Write \(A=UPU\) and \(\mathcal L=\log(2b)\). We need the following operator estimate:
\[
 \begin{split}
 0\preceq A&\preceq a_\rho U+D_\rho,\qquad D_\rho\succeq0,\\
 a_\rho&=C_0(1+b^2\rho^2)
                  \left[\frac1{b\rho\mathcal L}+\frac1{\mathcal L^2}\right],\\
 \operatorname{tr} D_\rho
        &\le C_0\operatorname{rank}(U)
                         \left[\frac SR+\frac1{\rho^2 R S}\right].   \tag{9}
 \end{split}
\]
The remainder pays for the completed strips. No assertion of small norm on modes concentrated there is required.

Take any v in this shell and put \(y=f^{-1/2}v\). By minimization in the whitened plane \(\langle v,Pv\rangle\) is at most the extension energy of any field agreeing with y on the observed edges modulo gradients. In particular use
\[
        a_t=e^{-\rho|t|}\chi(\cdot,t)y,\qquad
        \chi=1-(1-\eta_0)\prod_{i=1}^3(1-\eta_i)
\]
on tangent edges, evaluating at their anchors, with zero normal field. Use the cutoffs of SEED15 §4 with \(l=b\). Explicitly let \(u=\max(1,\lfloor b/8\rfloor)\), and for the grid walls in coordinate i take
\[
 \eta_i(x_i,t)=
   \left[1-\frac{\log(1+\operatorname{dist}(x_i,\text{walls})+|t|)}
                        {\log(1+u)}\right]_+ .
\]
The arithmetic progression extends past the tile. The time-independent \(\eta_0\) is one within \(2S\) of the rim, dropping linearly to zero over the next S sites. Thus the trial agrees on all walls and completed cells at zero, and the stems cost no additional energy by §2.

We bound the energy uniformly on superpositions. For each component w of y or first difference \(\nabla_i y_j\) with \(i\ne j\) entering the tangent curl, and for any direction h,
\[
               \|\nabla_h w\|_2\le C_0\rho\|w\|_2 .
\]
This follows by the product sine and cosine transform, with a difference of a vertex cosine giving an edge sine. For an edge sine use the adjoint difference including the two zero extensions, then discard endpoint terms. Applying a first difference to a component multiplies the coefficient by the corresponding g, preserving the range of indices. In particular the sums of squares of the first differences of y are \(O(\rho^2\|y\|^2)\).

On lines parallel to i split the available indices into intervals of lengths from b to \(2b\), merging a short final remainder. For each interval J,
\[
 \max_{J}|w|^2\le C_0\Big(b^{-1}\sum_J |w|^2+
                                   b\sum_{J\ {\rm internal}}|\nabla_i w|^2\Big)
\]
by comparing with its mean along paths. There are a bounded number of grid walls meeting or within u of each interval. Per interval the sum of \(\eta_i^2\) at fixed t is at most \(C_0 b/\mathcal L^2\). The sum of its squared differences in the coordinate-time plane over **all** t is at most \(C_0/\mathcal L\). These are the one-dimensional log profile and two-dimensional difference sums of SEED15 (12), also valid at a one-site shift. Multiply these estimates by the interval maxima and sum the intervals. The first type costs \(C_0(1+b^2\rho^2)\|w\|^2/\mathcal L^2\) and the second \(C_0(1+b^2\rho^2)\|w\|^2/(b\mathcal L)\). If a difference calls for shifted w values one may shift the profile instead and sum over the whole available w line.

The squared sums of the time envelope and its differences are \(O(1/\rho)\) and \(O(\rho)\), respectively. In the product rule use \(\chi^2\le C_0\sum_{i=0}^3\eta_i^2\) and the corresponding bound for squared differences. The contributions with \(i\ge1\) are therefore at most
\[
 C_0(1+b^2\rho^2)
    \left[\frac{\rho}{\mathcal L^2}+\frac1{b\mathcal L}\right]\|y\|^2
             \le a_\rho\|v\|^2.
\]
Keep the remaining positive terms, involving \(\eta_0\) or its differences, as a quadratic form \(D_\rho\) on the shell. On a separated unit product mode v, y has sup norm at most \(C_0\rho^{-1/2}R^{-3/2}\), and its first differences at most \(C_0\rho^{1/2}R^{-3/2}\). The rim mean squares of the cutoff and its differences are \(O(S/R)\) and \(O(1/(RS))\). Substitution and the time sums yield the last line of (9) after taking the trace in this basis.

### 5. Retained information

All upper bounds in this section use the full operator estimate (9), since an estimate on individual diagonal entries alone does not control coherent overlap. For the lower bound take the band of SEED15 §5 at \(d=H\). Its \(\asymp N_0\) orthonormal modes v have T eigenvalues bounded below by an absolute positive constant, and
\(\operatorname{avg}\langle v,Pv\rangle\ge c p\)
by the wall sampling test there. Hence
\[
 j_2\ge\tfrac32\operatorname{tr}(W^*T W)^2
    =\tfrac32\sum_{i,j}T_iT_j|P_{ij}|^2
    \ge c N_0 p^2 .                                                \tag{10}
\]
Here \(T_i\) are the diagonal values in a mode basis containing the band. Keep just its diagonal and apply Cauchy.

For an upper bound, \(B_*\le H\) already gives the needed order by \(j_2\le m\le C_0 N_0\). Otherwise \(p\asymp H/B_*\). Let \(\|\cdot\|_{\rm HS}\) be the Hilbert–Schmidt norm. Put \(x=H\rho\) and use dyadic x. On each nonempty shell \(\operatorname{rank}(U)\le C_0 N_0 x^3\) by counting indices. Also
\[
 \begin{split}
 \|P U P\|_{\rm HS}^2=\operatorname{tr} A^2
    &\le 2a_\rho^2\operatorname{rank}(U)+2\operatorname{tr}D_\rho,\\
 \|P U P\|_{\rm HS}
    &\le C_0\sqrt{N_0}\, p\, x^{3/2}(x^{-1}+1+x+x^2).               \tag{11}
 \end{split}
\]
For the first inequality use (9) on eigenvectors of A with eigenvalues at most one, splitting at \(2a_\rho\) or using \(a_\rho\lambda\le(a_\rho^2+\lambda^2)/2\). For the second use \(b\le H\), \(1/\mathcal L^2\le C_0 p\), \(\sqrt{S/R}\le C_0 p\) and \(H/\sqrt{RS}\le C_0 p\).

For every positive integer k scalar Jensen in eigenvectors of \(W^*TW\) gives
\[
 \operatorname{tr}(W^*T W)^{2k}
            \le \operatorname{tr}(W^* T^k W)^2=\|P T^k P\|_{\rm HS}^2.
\]
Indeed bound the kth power of each eigenvalue by the corresponding diagonal of \(W^*T^kW\), square it, and sum. Since \(\omega\ge c r\) and the Hilbert–Schmidt norm is monotone on positive operators, (11) and the triangle inequality yield
\[
 \|P T^k P\|_{\rm HS}
     \le C_0\sqrt{N_0}\,p
        \sum_{x\ {\rm dyadic}} e^{-c k x}
               (x^{1/2}+x^{3/2}+x^{5/2}+x^{7/2})
     \le C_0\sqrt{N_0}\,p\, k^{-1/2}.
\]
Split the sum at \(1/k\) and use geometric decay on the small side and exponential decay on the large side. Expanding (4) in positive powers therefore costs at most \(C_0 N_0 p^2\sum_{k\ge1}k^{-2}\). This handles the modes closest to zero without any uniform norm bound below one in the growing tile.

### 6. Information lost in the second projection

The upper bound follows from data processing in the Gaussian law. The loss is at most m, and also at most the information in the remaining coordinates on the second plane about the full first plane conditional on the second reading. By symmetry and SEED15 §§4–6 these quantities are at most \(C_0N_0 p\) and \(C_0N_0(1-p)\). Their minimum is at most \(2 C_0 N_0p(1-p)\).

For the lower bound, the two positive matrices inside the log determinants in (4), in increasing order, are
\[
           I-W^* T^2 W,\qquad I-(W^*T W)^2.
\]
Their difference is \(W^*T Q T W\). The second matrix is at most I, so the log determinant difference dominates the trace of that difference by concavity at the second matrix. Hence
\[
 \ell\ \ge\ \tfrac32\|Q T P\|_{\rm HS}^2
       =\tfrac34\|[T,Q]\|_{\rm HS}^2
       =\tfrac34\sum_{i,j}(T_i-T_j)^2|Q_{ij}|^2 .                   \tag{12}
\]
Projection loss is sensitive to coupling between frequencies of **different** transfer multipliers. Merely observing incomplete rank would give no such bound.

When \(B_*\ge K H\) for a sufficiently large absolute K, use \(m\ge c N_0 p\) from SEED15 and \(j_2\le C_0 N_0 p^2\) from §5. Choose K so that \(C_0/(1+K)\le c/2\). This already gives \(\ell\ge c N_0p/2\) in this regime.

Fix this K and suppose \(B_*\le K H\). Choose a small **fixed** \(\delta>0\) depending only on K and the absolute constants below. Use the band in SEED15 §5 with \(M_\delta=\lfloor\delta R/(8H)\rfloor\) replacing its M, namely
\[
  0\le n_1\le M_\delta,\qquad M_\delta\le n_2,n_3\le 2M_\delta,\qquad
                  v\ \text{polarized along }(0,-g_3,g_2).
\]
Let E denote its orthogonal projection in this paragraph. It has rank comparable to \(\delta^3 N_0\) and \(c_1\delta/H\le r\le C_1\delta/H\). Write U for the whole low-frequency projection \(r\le 2C_1\delta/H\). The T eigenvalues on E and on \(I-U\) are separated by at least \(c_\delta>0\) for all sufficiently large H, by monotonicity and \(\omega(r)/r\to1\). The transverse inequality SEED14 (14) gives
\[
 \|U Q U\|=\|U V\|^2
       \le \sup_{U} f\;\|f^{-1/2}V\|^2
       \le C_2\delta B_*/H\le\tfrac12                         \tag{13}
\]
if \(\delta\) is small enough. Indeed \(V=f^{1/2}\Pi D(D^*\Pi f\Pi D)^{-1/2}\) can be used, and the infinite-line energy dominates the free finite one of SEED14.

The complementary trial gives the lower bound
\[
             \operatorname{tr}(E Q E)\ge c_\delta N_0(1-p).          \tag{14}
\]
For each of the stated modes v use the complementary trial of SEED15 §5. In the plane set only the direction-2 component to
\((1-\eta_0)(1-\eta_1)(1-\eta_3)v_2\), calling this plane field a. It vanishes on the observed wall edges and completed strips, and the stem correction of §2 applies. Therefore \(f^{1/2}\Pi a\) belongs to the range of Q, and
\[
         \langle v,Qv\rangle\ge
           \frac{f(r)|\langle v,a\rangle|^2}
                {\langle\Pi a,f\Pi a\rangle}.
\]
A zero trial contributes zero. For the denominator take the extension with \(e^{-r|t|}\) and the complementary cutoffs at t. The second line of SEED15 (12) gives
\(C_0[1/B_*+r+1/(rRS)]\), an upper bound at most \(C_\delta(1/B_*+1/H)\). This uses only the product-rule estimate, at the actual frequency r. The band mean of \(\langle v,a\rangle\) is bounded below. In the middle half of the tile, take sites at distance at least u from the coordinate 1 and 3 walls, a fixed positive fraction including for \(b=2\). There the multiplier on \(v_2\) is one. Its polarization weight is bounded below. The averages of squared sines or cosines in coordinates 2 and 3 are bounded below after removing their normalization, by summing the doubled angles on consecutive indices. Likewise for coordinate 1, averaging indices zero through \(M_\delta\). All three estimates are uniform there since \(M_\delta\to\infty\). This proves a positive mean, hence a positive mean square. Since \(f(r)\ge c\delta/H\), we get (14) including the band count.

As \(E\preceq U\), the projection identity and (13) imply
\[
 \|(I-U)Q E\|_{\rm HS}^2
   =\operatorname{tr}(E Q E)-\operatorname{tr}(E(U Q U)^2 E)
   \ge\tfrac12\operatorname{tr}(E Q E).
\]
Use (12) on the separated frequencies to conclude \(\ell\ge c_\delta N_0(1-p)\) here. The choice of K and then \(\delta\) was absolute. Together the two regimes prove (5). The auxiliary lower-frequency band is a calculation in the same linear slab at separation H. It invokes no Wilson estimate at a larger separation.

### 7. Restoring the law and the physical remainder

Since \(N\asymp s^3/R^3\), equations (5) and (6) give the last two scales in (2) before conditioning. In (1) we have \(p\ge c/\log(2H)\) and \(p(1-p)\ge c/H\). Thus both errors of (6) are smaller than even the loss scale, uniformly. Equation (3) and the bounded label corrections complete (2). In particular
\[
 \frac{I(B_0;Z\mid B_1,C)}{I(B_0;B_1\mid C)}
                            \asymp \frac{b\log(2b)}{H}.
\]
For \(b=H\) a cutoff-independent constant times the two-wall cost cannot cover the omitted prediction at this same separation.

At the physical separation use the actual X and Y with their original prefixes \(B_X,B_Y\), and any two deterministic readings \(A=A(X), C=C(Y)\) of SEED12. Write \(\bar X=(B_X,A)\), \(\bar Y=(B_Y,C)\). The following identity displays the cost still required:
\[
 \begin{split}
 I(X;Y)-I(A;C)
    ={}& I(\bar X;\bar Y)-I(A;C)\\
       &+ I(\bar X;Y\mid\bar Y)+ I(X;Y\mid\bar X).                 \tag{15}
 \end{split}
\]
Indeed first expose \(\bar X\) and then \(\bar Y\) within the resulting prediction. Every term on the right is nonnegative. The middle term is the second-projection loss for these enlarged readings. The initial microscopic projection in (2) includes no new deterministic infrared label at Z. It therefore does not identify this term in (15). In particular, (2) transfers no lower bound from Z to Y. Each of the two conditional terms of (15) can be upper-bounded by its corresponding late residual with a full opposite skin and constant opposite pin as in SEED14 (19). The resulting absolute scale is still too large. Also a bound on the coarse table \(G(A;C)\) remains necessary for the specific sufficient test of SEED12 (2).

## Not done / not checked

**GAP:** The calculation controls the second projection at a fixed microscopic separation with matched cells and the full Wilson prior. It gives no uniform attenuation at \(j-i\asymp s\). In particular a small two-wall signal can coexist with substantial conditional signal in the eliminated links. At fixed physical side take \(s=\lceil L_{\rm phys}/a_{\rm mesh}\rceil\) with the issued fit where required. A seed would require the missing infrared controls jointly in the prescribed order, for instance eventual cutoff success at frequently returned outer indices, with the remaining masks, matching, parity, reconstruction and divergence hypotheses unchanged. Nothing here proves a continuum gap.

## Resume here

At a larger separation the exact conditional cost of the second projection is a natural quantity to test together with the retained signal. A useful sufficient comparison would keep the full far-side conditional law after revealing its walls. The commutator in (12) gives a check on such an estimate in the linear slab. Its diagonal counterpart alone would miss the lower bound for the projection loss.
