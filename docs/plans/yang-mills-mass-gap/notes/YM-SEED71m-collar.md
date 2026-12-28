# YM-SEED71m. A propagated Wilson collar at fixed depth

## Result

Take a one-bit mask with its actual outer observations. Delete one full step of time–space couplings at depth \(H+1\) from the high plane, keeping all other Wilson interactions, including the spatial squares throughout the collar. Recompute the conditional visible law at the **same** original outer history and average over the same independent layer signs. This reference retains a continuous interacting hidden field of depth H. It need not factor over windows of any fixed length in the longitudinal direction.

Write \(\mathbb P\) for the original evenized joint law of SEED71j and \(\mathbb Q_H\) for the comparison including the original history marginal. For each fixed integer \(H\ge1\), as \(\beta,s\to\infty\) with \(\log(2+\beta)=o(s)\), there is \(c_H>0\) and an event E with
\[
              \mathbb P(E^c)=o(1),\qquad
              \mathbb Q_H(E)\le e^{-c_Hs^3}.                       \tag{1}
\]
The proof compares two forecasts **on original-law histories**. The free inner boundary increases a local conditional variance in the Gaussian model. A localized Gibbs estimate transfers this test to the comparison law even when earlier revealed values come from the original law. As in SEED71j, the unsigned comparison is exponentially expensive. The signed density and its remaining price are given in §7.

## Labels

**Conjectured** pending independent review. **Source-claims** for SEED71i–l and their ordinary Wilson inputs. The PI suggested the global deleted step, the paired orientation flip, and the free-end profile. Author-side readers checked the conditional column comparison and the orientation odds. Paper only.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in SEED41e-odds SEED69-common-frame SEED71d-blanket SEED71i-odd-kernel SEED71j-product-reference SEED71l-memory
do
    git show c91b42769:"$N/YM-$f.md" | grep -n '^#'
done
~~~

### 1. The normalized reference

Use the original periodic SU(2) field on \(4s,8s,8s,8s\), positive-link product Haar and density proportional to \(\exp(-\beta\sum_f c_f)\), with \(c_f=1-\operatorname{Re}U_f=|1-U_f|^2/2\) in unit quaternions. Keep the active spatial index j, free links F, boundary chart \(B=(P,W,[K])\) and connector sign \(S=\pm1\) of SEED71c–d. V denotes the \(54s^2\) longitudinal shell links on each level \(0\le x_j=r<s\), O all raw links off F and V. Keep \(\mathcal H_0=\sigma(O,B)\). In the following formulas \(\lambda\) is the original conditional law of \(F,V\) given \(\mathcal H_0\).

Put \(n=t_{\rm time}-2s\), so that \(n=0\) is the first high exterior time plane. Let \(J_H\) be all time–space plaquettes based at \(n=-H-1\). At fixed history use
\[
 d\lambda_H=
   \frac{\exp(\beta\sum_{f\in J_H}c_f)}
        {\int\exp(\beta\sum_{f\in J_H}c_f)\,d\lambda}\ d\lambda .  \tag{2}
\]
Factors involving only observed data cancel. The history distribution stays unchanged. For both laws, draw independent uniform signs \(\xi_r\) and expose \(\bar V_r=\xi_r V_r\). Project to the history and these visible links to obtain \(\mathbb P,\mathbb Q_H\). They are equivalent at finite parameters, also on every common projected prefix. We use the full signed readings \(\bar V_r\) in those prefixes. Only the analysis has access to \(\xi_r\).

Work in the middle half of the three spatial coordinates of \([0,s-1]^3\) on \(n=0\). On any fixed patch, all spatial links at depths \(1,\ldots,H\) are free in F for large s. The vertical links up to the boundary are free as well. The chart is away from this patch. At \(n=0\) only the j links in V are unobserved at \(\mathcal H_0\). For every positive top spatial edge x, let \(R_x\) be its three-edge detour through \(n=1\), which uses O alone. The outward face cost is \(|U_{x,0}-R_x|^2/2\). No longitudinal boundary or lateral factorization is being imposed.

### 2. Which Gaussian quantity changes

Use tangential Fourier variables k, \(q_i=e^{ik_i}-1\), \(\lambda_k=|q|^2,\ L=\lambda_k-|q_j|^2\), and \(\alpha=e^{-\theta}\) with \(2\cosh\theta=2+\lambda_k\). Fourier integrals use normalized measure. The Gaussian energy is the squared curl norm, with the factor \(1/2\) in the exponent understood. Its boundary symbol acts on the j component of the boundary data with all other tangential components pinned.

Fix vertical gauge by transporting the inward levels to the boundary. The vertical differences have ordinary squared norms. The component parallel to q has no tangential curl cost and extends constantly to the free end. For transverse boundary value \(v_0\) the inward part minimizes
\[
             \sum_{l=1}^H (|v_l-v_{l-1}|^2+\lambda_k|v_l|^2).
\]
The terminal condition \(v_{H+1}=v_H\) means that the difference equation at H contains just one bond in the stack. Solving it gives
\[
 \frac{v_l}{v_0}=
   \frac{\cosh((H+1/2-l)\theta)}{\cosh((H+1/2)\theta)}
                 =:b_l,\qquad
    D_H(k)=1+L+(1-b_1)L/\lambda_k .
\]
The fraction denotes scalar multiplication on the transverse subspace. The minimum inward energy is \((1-b_1)|v_0|^2\) by summing the difference equation. The unit term is the outward tether and L is the top tangential curl cost. The infinite-depth symbol of SEED71j (6) replaces \(b_1\) by \(\alpha\). Hence
\[
 D_\infty-D_H=
       \frac{L}{\lambda_k}\frac{\alpha^{2H}(1-\alpha^2)}
                                      {1+\alpha^{2H+1}}>0          \tag{3}
\]
for \(L>0\). The point \(\lambda_k=0\) does not affect the integral. For comparison a zero transverse boundary value at \(H+1\) would instead give \(b_1=\sinh(H\theta)/\sinh((H+1)\theta)<\alpha\). Equation (2) gives the free end.

With just **one** free j edge at the boundary the projected variance is
\[
    v_H=(\int D_H)^{-1}>v_\infty=(\int D_\infty)^{-1},\qquad
                 \Delta=e^{-v_\infty/2}-e^{-v_H/2}>0 .             \tag{4}
\]
Indeed the boundary potential of a single unit edge has Fourier transform of modulus one. Minimize in the interior and invert this one-dimensional precision as in SEED71l §2. The modulus in the characteristic-function comparison will remove any fixed shift from the pins.

We will also need a compact approximation with a rate for the finite stack. With just this one top variable and all inward tangential ones free, let A be the matrix of the squared energy on free variables in one color, so the energy is \(x^\top A x\). This includes the vertical tether and differences, all spatial curls, and zero variations on the other top edges. The telescope along each column gives \(a_H I\le A\le C_H I\) for positive constants, the upper bound by bounded incidence. The solution \(a=A^{-1}{\bf e}\) with unit source at the top hole has entry \(v_H\) there. Truncate the geometric series for \(A^{-1}=C_H^{-1}\sum_{l\ge0}(I-A/C_H)^l\) after R terms. The resulting \(a_R\) has support within \(C(R+1)\) of the hole and
\[
        \|A a_R-{\bf e}\|_2+|a_R({\bf e})-v_H|
                         \le C_H e^{-b_H R},\qquad b_H>0.          \tag{5}
\]
Here \(a_R({\bf e})\) denotes its top entry. This estimate uses the fixed depth. Constants denoted by C or c with subscript H below may change between lines.

### 3. Common signed pins at every prefix

Choose a deterministic array of top j holes with fixed large spacing p in the middle half described in §1. All holes are unpinned initially. Condition on \(\mathcal H_0\) and every exposed visible link except the holes. Reveal the **entire** exposed hole links in a deterministic order, writing \(\mathcal J_l\) for the history through l holes, including the initial pins. There are \(N\ge c s^3/p^3\) holes. The number per level is at most \(s^2/100\) by taking p large. All choices will be fixed before the regulator limit.

To use (2) at these pins, define \(\mathcal A_r\) to consist of retained faces with just one V link on level r and all other links in O. These are exactly the retained odd exterior faces. Indeed by SEED71d and SEED71i the hidden flip \(T_r\) changes only the crossing squares \(\Gamma_r\), each with one V link. Negating also \(V_r\) restores every retained mixed factor. Other factors involving V have either two visible links at the same level or just one and three O links. This reasoning still applies when some of the crossing factors are deleted. In particular \(\mathcal A_r\) includes at least the \(9s^2\) outward faces on \(n=0\) with the two other spatial coordinates in \([-s,2s-1]\). It also includes other odd faces, which must be kept in the sign weight.

For a full exposed list set \(D_r^{\rm out}=\sum_{\mathcal A_r}\operatorname{Re}U_f(\bar V,O)\). Transform the hidden variables by the flips \(T_r\) with \(\xi_r=-1\) and use \(\bar V\) as the visible variables. These changes preserve Haar, O and B. Disintegration at the chart is valid because the transformations preserve its fibers and the underlying Haar law. At fixed transformed variables the sign weights under (2) are proportional to
\[
                     \exp\{\beta\sum_r \xi_r D_r^{\rm out}\}.
\]
This follows also by pairwise change of variables, with the conditional normalizer in (2) fixed. Use as \(\hat\xi_r\) the sign of the sum on \(\mathcal A_r\) restricted to the faces avoiding **all** holes, ties set to plus.

On the original unflipped field the sum on \(\mathcal A_r\) is at least \(|\mathcal A_r|/2\) simultaneously except with probability \(s e^{-c\beta s^2}\), for sufficiently large \(\beta\), by SEED71i (7). A level has at most \(6s^2/100\) missing faces. Thus with that same guarantee on the augmented original space the estimates \(\hat\xi_r\) recover all \(\xi_r\), and the visible initial sums have absolute values at least \(|\mathcal A_r|/3\). Whenever this last observable condition holds, every completion satisfies \(\hat\xi_r D_r^{\rm out}\ge|\mathcal A_r|/4\). In particular under the augmented reference,
\[
   \Pr_{\mathbb Q_H}(\xi\ne\hat\xi\mid\mathcal J_l)
                               \le s e^{-c\beta s^2}               \tag{6}
\]
at **every** prefix of such a history. This is a reference posterior bound on original-law data. It follows by averaging the complete conditional odds. No assumption on the typical reference pins enters.

We may therefore compute the reference forecast given \(\xi=\hat\xi\) at a cost at most twice (6) for a unit-modulus test. At this conditioning each known raw visible link equals \(\hat\xi_r\bar V_e\), with no further sign constraints on remaining links. The readings conditioned on under both laws remain the full \(\mathcal J_l\).

### 4. Uniform localization of the finite stack

At an original history satisfying the visible orientation condition, take the reference given the estimated signs. In a central spatial region containing all patches with a margin proportional to s, fix the vertical links and the spatial links outside the region. Transport all internal spatial links to the top by the vertical paths. At these fixed verticals this is a product of left and right rotations preserving Haar. Write \(U_{x,l}\) for the resulting link in column x at depth l. The internal vertical square costs are \(|U_{x,l}-U_{x,l-1}|^2/2\). Spatial square costs at any depth retain their usual form by cancellation of the vertical transports. There is no lower tether, since (2) removes precisely those faces. All these statements concern local moves with their incident faces inside the region. The history and the chart impose no constraints on the moved variables except the specified top pins.

For each column put
\[
 \begin{split}
  C_x&=|U_{x,0}-R_x|^2+\sum_{l=1}^H|U_{x,l}-U_{x,l-1}|^2,\\
  B_x&=\sum_{l=0}^H|U_{x,l}-R_x|^2\le (H+1)^2 C_x,\\
  P_x&={\bf1}_{\{\text{top pinned}\}}|U_{x,0}-R_x|^2,\qquad
  K_x=\sum_{f\ni x}|1-R_{\partial f}|^2 .
 \end{split}
\]
In \(K_x\) use the incident top spatial squares. Each template loop is exactly the corresponding loop in plane \(n=1\) up to conjugation. Pinned top costs can be retained as constants. At a fixed prefix set \(u_x=\beta E_{\rm ref} C_x\) under the indicated conditioning. For any central column x within a fixed patch and all large s,
\[
     u_x\le C_H\sum_y e^{-b_H\,{\rm dist}(x,y)}
                           [1+\beta(P_y+K_y)]
                    +C_H\beta s^3 e^{-b_H' s}.                    \tag{7}
\]
The summation is over a central enlarged region. Distances are in the graph of spatial edges adjacent by a shared square. Graph balls of radius r contain at most \(C(r+1)^3\) edges. All constants are uniform in the pin values, the subset of holes already revealed, and the fixed vertical and lateral values.

Here is a proof. On a ball A of columns with its one-step enlargement \(A^+\) internal, fix the other columns. Compare the conditional integral of \(\exp((\beta/4)\sum_{x\in A} C_x)\) with the normalizer. Retaining half the vertical and outward costs in the numerator and discarding the nonnegative spatial prices of touched faces bounds the numerator by \((C\beta^{-3/2})^m\), with m the number of free links inside A. Integrate the chains starting at the free bottom, ending at the top tether for a free top. This uses the Haar cap integral of SEED71i §3. In both integrals omit factors constant outside the touched set and include the same pinned tether constants.

In the denominator restrict each free spin in A to chord distance \(\beta^{-1/2}\) of its template. This gives Haar mass at least \((c\beta^{-3/2})^m\). Triangle inequalities on vertical pairs and on products around the touched squares bound the action cost on this set in the exponent by
\[
    C_H\left[|A|+\beta\!\sum_{y\in A^+}(P_y+K_y)
                           +\beta\!\sum_{y\in A^+\setminus A} C_y\right] .
\]
Indeed replace the four edges by their templates and use \(B_y\le(H+1)^2 C_y\) for exterior columns of the touched squares. The Haar powers cancel exactly. Jensen and then averaging the remaining columns give, for the ball of radius r and \(X_r=\sum_{y\in A}u_y\),
\[
     X_r\le C_H\left[\sum_{y\in A^+}(1+\beta(P_y+K_y))
                                           +X_{r+1}-X_r\right].
\]
The coefficient on \(X_{r+1}\) after rearrangement is strictly below one. Iterate up to a radius proportional to s, using \(C_y\le4(H+1)\) at the end. This proves (7), also after removing the extra conditioning. The estimate holds separately at every raw prefix. It does not require a simultaneous resampling of the true histories.

On the augmented original field, with probability tending to one, the estimated signs are correct and
\[
      \sum_y B_y^{\rm pin}\le C s^3,\qquad
      B_y^{\rm pin}=1+\beta\big(|U^{\rm true}_{y,0}-R_y|^2+K_y\big). \tag{8}
\]
Use all central top spatial edges including future holes, so this is a common envelope for the right side of (7) for every prefix. The tether squares and template squares are actual plaquettes, with bounded multiplicities. SEED41e (3) applied to the distinct faces, or in finitely many orientation classes, gives (8) by exponential Markov with a sufficiently large constant. The use of future values is only to dominate a family of deterministic inequalities on the original sample. No future hole is conditioned on in a forecast.

### 5. Reference forecasts on original histories

For each hole x use a fixed color i at its tail, and the real test
\[
       X_x=\tfrac12\sqrt\beta\, i\cdot
                \operatorname{Im}\big((\bar V_x R_x^{-1})^2\big).
\]
It is unchanged by either orientation. Its characteristic function at frequency one is computed before the whole link is added to the history. Denote by \(\phi^{(H)}_x\) that conditional characteristic function under \(\mathbb Q_H\). We will show that for sufficiently large fixed R and fixed spacing p of order R, the average error of its modulus is small under \(\mathbb P\).

Work first with correct estimated orientations under the reference, at fixed verticals and exterior as in §4. On the patch of radius \(C(R+1)\) around x use deterministic vertex frames from the templates \(R_y\), based at the tail of x. All frame paths and their plaquette fillings are fixed within a slightly enlarged patch. For instance use coordinate paths on the top lattice, filling a path exchange by unit squares. Write \(u_{y,l}\) and \(r_y\) for the resulting framed links and templates. The root is unchanged. In these frames each \(|1-r_y|^2\) is at most \(C_R\sum K_z\) over the enlarged patch by the loop fillings. In particular all frames are fixed by the conditioning and independent of the verticals.

For a function \(D_y\ge0\) write \(\mathcal S_x D\) for its sum over this enlarged patch. Put
\[
   J_y=1+\beta(P_y+K_y),\qquad
   L_y=C_H\sum_z e^{-b_H{\rm dist}(y,z)}J_z
                                  + C_H\beta s^3 e^{-b_H's}.
\]
Increase constants in the definition if needed. By (7) and the frame bound,
\[
   E_{\rm ref}\sum_{y,l\ {\rm in\ patch}}\!
     \beta\big(|1-u_{y,l}|^2+|1-r_y|^2\big)
                            \le C_{H,R}\mathcal S_x(L+J).          \tag{9}
\]
For the exponential tail in (5) we use a sharper version: the coefficient on \(\mathcal S_x L\) from the distances to templates is bounded by \(C_H\), and all frame errors cost at most a **polynomial** in \(1+R\) times \(\mathcal S_x J\). Indeed there are \(O((1+R)^3)\) columns, each path exchange uses at most \(C(1+R)^2\) unit faces counting repeats, and the triangle inequality followed by squaring costs at most the square of this count times the sum of the local template prices.

Take spacing large enough that this patch has only one top hole. Write \(l_{y,h}=\sqrt\beta\,i\cdot\operatorname{Im}u_{y,h}\), \(r'_y=\sqrt\beta\,i\cdot\operatorname{Im}r_y\), and \(\mathbf l_{\rm free}\) for the free coordinates of this linearization where needed. For the compact variation \(a_R\) of (5) apply left rotations in the framed links with generator \(i\,a_R\), scaled by \(1/\sqrt\beta\). Write \(\partial\) for that derivative and Z for the derivative of the full negative log density \(\beta S_{\rm ref}\) in that direction. Then
\[
 \begin{split}
    X_x&=l_{x,0}-r'_x+\varepsilon_1,\\
    Z&=\langle A a_R,\mathbf l_{\rm free}\rangle
                              +b_{\rm pin}+\varepsilon_2,\\
    \partial X_x&=a_R({\bf e})+\varepsilon_3 .                     \tag{10}
 \end{split}
\]
The fixed term \(b_{\rm pin}\) is the linearized energy derivative from the known top entries and the templates. Specifically take the bilinear pairing of spatial curls with the curls of \(a_R\), pair adjacent column differences with those of \(a_R\), and add the pairing of top deviations \(l_{y,0}-r'_y\) with the top variation. Set the free entries of l to zero in this expression to obtain \(b_{\rm pin}\). All neighbors touched by the variation lie inside the patch, so this is independent of the unseen lateral and vertical values. The same is true of the shift \(-r'_x-b_{\rm pin}\).

For detail the quadratic part of the face price at identity is one half the square of the sum of signed imaginary increments. The tether has the same form with a difference of two increments. Thus the first-order expansion of the scaled score has exactly the second line of (10), without a multiplicative coupling left over. The remainders in the first two lines are bounded by \(C_{H,R}\sqrt\beta\) times the sum of squared chords to identity of all entries used, by smoothness, Taylor expansion near the identity and boundedness away from it. The last error is bounded by \(C_{H,R}\) times the sum of unsquared chords there. Consequently their total conditional first moment is at most
\[
                  C_{H,R}\beta^{-1/2}\big(1+\mathcal S_x(L+J)\big).
\]
The missing tail \(\langle {\bf e}-A a_R,\mathbf l_{\rm free}\rangle\) costs at most
\[
 C_H e^{-b_H R}(1+R)^{C_H}
                              \big(1+\mathcal S_x(L+J)\big)        \tag{11}
\]
in conditional first moment, by (5), (9) with the polynomial refinement and Cauchy–Schwarz. This is why the dependence on patch size in the frame estimate matters.

For \(Y=X_x+r'_x+b_{\rm pin}\), (10)–(11) approximate Y by Z. Haar integration by parts gives \(E_{\rm ref} Z e^{\mathrm i uY}=\mathrm i u E_{\rm ref}[(\partial Y)e^{\mathrm i uY}]\). Hence the conditional characteristic function of Y on \(0\le u\le1\) solves the equation with derivative \(-u v_H\) times the function up to the sum of the indicated errors, including (5). Integrating to one costs at most that sum. The phase converting back to \(X_x\) is common to all the extra conditioning in §4, so averaging those conditional functions preserves the bound before taking the modulus. Finally (6) allows the orientation mixture. This yields on the visible good histories
\[
 \big||\phi^{(H)}_x|-e^{-v_H/2}\big|
 \le \left[C_H e^{-b_H R}(1+R)^{C_H}+C_{H,R}\beta^{-1/2}\right]
                 (1+\mathcal S_x(L+J))+2s e^{-c\beta s^2}.         \tag{12}
\]
All integration by parts here is in the **reference** law, at its own positive conditional density with the actual observed values. No reference typicality or global chart cutoff has been invoked.

For fixed H,R choose \(p\) proportional to \(1+R\), with a sufficiently large factor also accommodating the fixed support of the original test below. On (8), the average over holes of \(1+\mathcal S_x(L+J)\), using at each hole its own past, is at most \(C_H p^3+o(1)\). Indeed the enlarged patches can be disjoint. Bound every \(J_y\) by the same \(B_y^{\rm pin}\), sum the exponential kernel by bounded degree and polynomial volume, then divide by \(N\ge c s^3/p^3\). The side term vanishes since \(\log(2+\beta)=o(s)\). Thus the average in (12) can be made arbitrarily small in the limit by increasing fixed R. This comparison is on the original-law histories, simultaneously over the deterministic reveal order.

### 6. The original forecasts and the separating event

Write \(\phi^{(\infty)}_x\) for the forecast under \(\mathbb P\) at the **same** prefix. We detail the one-hole application of SEED71l, since the conditioning on previously recorded links matters.

Take a small fixed \(\eta>0\) and the single-site form of SEED71l §2. The compact decomposition of the outward unit face t is \(t=da+b+g\) with \(\|g\|_2\le\eta\), \(d^*b\) supported on the pins, and \(a\) supported on the free interior and the lone top hole. It gives \(|\langle da,t\rangle-v_\infty|\le\eta\). Indeed in the proof there the one remaining boundary row t reads the sole free top coordinate. Use the associated compact loop proxy \(B_b\) on the pinned graph, orienting every pinned visible edge by \(\hat\xi\). The exceptional original probability in §3 pays its possible \(C_b\sqrt\beta\) error in \(L^2\). Use the top hole tail as root throughout, keeping the same color as in §5. Reach all required pinned cycles through the outward normal path to \(n=1\). Path comparisons at that common root cost \(o_{L^2}(1)\) by the finite-loop estimate of SEED71j.

Take R large compared to this fixed support and p large enough to separate it from every other hole. The original free variations fix the chart, O, the reserve for orientation, and all previously observed links. In the original integral with the independent signs held fixed they leave \(\mathcal J_l\) unchanged before the current observation. Thus SEED71l (7) applies to \(X_x-B_b\) on this filtration. Its predictable shift does not affect the modulus. In the ordinary field denote the framed curvature paired with g by \(F_i(g)\). The result is
\[
 \big||\phi^{(\infty)}_x|-e^{-v_\infty/2}\big|
     \le \eta+E_{\rm aug}[|F_i(g)|+D_x\mid\mathcal J_l],
                         \qquad \|D_x\|_2=o(1).                   \tag{13}
\]
The error is uniform over translated fixed supports. The variables \(F_i(g)^2\) have mean at most \(\eta^2+o(1)\), bounded second moments and vanishing covariance at unbounded separation by SEED71j (8). For any deterministic block of a positive fraction of the holes their centered empirical average therefore tends to zero in \(L^2\). Apply the nested projection argument SEED71j (12) to the current full-link histories on the augmented original space. It uses only those block estimates and orthogonality of increments on successive blocks. By conditional Jensen the average right side of (13) is at most \(2\eta+o_{\Pr}(1)\).

First choose \(\eta<\Delta/100\), then R large at that fixed support so that the limiting bound from (12) averaged over the holes is below \(\Delta/32\), then take the regulator limit with this fixed spacing. With \(\mathbb P\)-probability tending to one at least half the steps therefore have
\[
                  \big||\phi^{(\infty)}_x|-|\phi^{(H)}_x|\big|
                                                \ge\Delta/2 .
\]
This is a predictable condition defined from the common observations. At such a step the conditional total variation of the new **whole link** is at least \(\Delta/4\), since the absolute difference of the means of a unit-modulus test is at most twice total variation. The conditional affinity is at most \(1-\gamma\), with \(\gamma=\Delta^2/32\).

Let \(\ell_l\) be the density of the \(\mathcal J_l\) reference law relative to the original one, and let \(G_l\) count these steps. Then \(\sqrt{\ell_l}(1-\gamma)^{-G_l}\) is a nonnegative supermartingale under \(\mathbb P\), because the conditional mean of each square-root likelihood increment is the conditional affinity. The pin laws may differ, but \(E_{\mathbb P}\sqrt{\ell_0}\le1\). For \(E=\{\ell_N\le (1-\gamma)^{N/2}\}\),
\[
   \mathbb P(E^c)\le \mathbb P(G_N<N/2)+(1-\gamma)^{N/4},\qquad
   \mathbb Q_H(E)\le (1-\gamma)^{N/2}.
\]
This proves (1) using the fixed packing density.

### 7. The exact signed price

At the fixed original \(\mathcal H_0\) let \(\mu,\nu_H\) denote the two exposed visible laws of §1. At a reading v use the original signed functions \(m(v)=A(v)/C(v)\) from SEED71i (2). This is the original sign forecast evaluated on the exposed assignment. Its modulus is unchanged by the flips. The conditional sign given a randomized reading without its orientation is a different statistic. With \(W_H=\exp(\beta\sum_{f\in J_H}c_f)\) one has exactly
\[
   w_H(v)=\frac{d\nu_H}{d\mu}(v)
       =\frac{E_{\rm aug}[W_H\mid\mathcal H_0,\bar V=v]}
                         {E_{\rm W}[W_H\mid\mathcal H_0]},\qquad
   \mathcal T_H(\mathcal H_0)=\int\frac{m(v)^2}{w_H(v)}\,d\mu(v).  \tag{14}
\]
The conditional expectations include the hidden links and in the numerator the original orientation mixture. This is the squared density integral of \(m\,d\mu\) against the reference. Equivalently using SEED71j (3), with \(D_0=\int C\,d\bar\kappa\), \(\bar\kappa=\prod_r\bar\kappa_r\), it equals
\(\int A^2/(D_0 C w_H)\,d\bar\kappa\). The common pressure is retained.

Binary data processing of (1) gives an unsigned pressure bound.
\[
 E_{\rm W}\log E_{\rm W}[W_H\mid\mathcal H_0]
 -E_{\rm aug}\log E_{\rm aug}[W_H\mid\mathcal H_0,\bar V]
       =D(\mathbb P\Vert\mathbb Q_H)\ \ge\ (1-o(1))c_Hs^3-\log 2 .
\]
Both terms use the original histories. For any \(0<c'<c_H\), split off histories with \(\mathcal T_H>e^{c's^3}\) and apply Cauchy–Schwarz on E. This gives
\[
       E_{\rm W}|m|\le \mathbb P(E^c)
            +\Pr\{\mathcal T_H>e^{c's^3}\}+e^{-(c_H-c')s^3/2}.     \tag{15}
\]
With m replaced by one the left side becomes one, so \(\int w_H^{-1}d\mu>e^{c's^3}\) with outer probability tending to one. Thus the unsigned second moment is too large even with an interacting hidden field. A small enough signed price would suffice by SEED71i (1).

## Not done / not checked

**GAP:** The middle probability in (15) for the actual signed density is open. Separation tests the particular deletion (2). It does not apply to every possible boundary interaction, determine sign readability, or resolve the unsigned chart or the full physical seed. A fixed-depth constant cannot be used at increasing H without quantitative control.

The statement is on the same running family at \(s=\lceil L_{\rm phys}/a_{\rm lat}\rceil\), subject to the displayed growth condition. The side penalty in (7) is explicit. Take the cutoff at fixed issued index before the original outer returns. The Gaussian calculation only sets a fixed test tolerance. No mass-gap assertion is made.

## Resume here

A deeper trial must either suppress the fixed-depth forecast mismatch or compensate the missing inward boundary contribution. In the quadratic model the missing term is the transverse multiplier in (3). The sign question is whether a correction affordable under the same pin law controls (14).
