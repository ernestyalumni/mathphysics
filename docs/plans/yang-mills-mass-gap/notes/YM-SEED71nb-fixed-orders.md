# YM-SEED71nb. Fixed bottom approximations and massive resolvents

## Result

Use the reference \(\mathbb Q_g\) of SEED71n at fixed depth \(H\ge1\), with the true \(\mathcal H_0\) marginal. On the one-bit masks let \(\mathbb P\) be the original evenized law. There are events E and \(c>0\) such that
\[
                  \mathbb P(E^c)=o(1),\qquad
                  \mathbb Q_g(E)\le e^{-c s^3}                     \tag{1}
\]
in each of the following cases as \(\beta,s\to\infty\).

* Use the positive walk polynomial \(g=f_R\) of SEED71n (4) at any fixed order R, with \(\log(2+\beta)=o(s)\).
* Use a fixed positive finite sum of massive resolvents \(g(x)=\sum_{j=1}^m a_j/(x+t_j)\), \(a_j,t_j>0\), with \(g\le f\) on \(0<x\le12\) and \(\beta=O(s)\). In particular this includes the lower quadratures of SEED71n §4. The interaction in this case can reach across the whole cube.

The constants may depend on the depth, the chosen approximation and the bound on \(\beta/s\) in the second case. The massless multiplier f itself is outside the result. As for the free collar, the cost is unsigned. Section 5 states the remaining signed comparison.

## Labels

**Conjectured** pending independent review. **Source-claims** for SEED71j–n. The PI checked the free collar recurrence and the sign of the fixed-order Gaussian mismatch. Paper only.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in SEED71j-product-reference SEED71l-memory SEED71m-collar SEED71n-compensation
do
    git show 2ea7b97d5:"$N/YM-$f.md" | grep -n '^#'
done
~~~

### 1. The scalar variance test

The high-plane experiment and the sparse single-site test are those of SEED71m. At depth H put the correction on the open bottom cube of SEED71n. At the flat field in the infinite planar model let \(D_{H,g}(k)\) be the minimized squared energy for unit top j amplitude at tangential frequency k. Use \(\lambda=\sum_i(2-2\cos k_i)\) and \(L=\lambda-(2-2\cos k_j)\). The transverse profile has bottom addition \(\lambda g(\lambda)|v_H|^2\) in the notation of SEED71n §1. Put \(r_g=\lambda(f-g)\). For \(0\le g\le f\),
\[
   \frac L\lambda\alpha^{2H} r_g
       \ \le\ D_\infty-D_{H,g}\ \le\ \frac L\lambda r_g .          \tag{2}
\]
The left side uses the infinite continuation minimizer in the reduced form. For the right side use the reduced minimizer in the full form. Its bottom transverse amplitude is at most the initial transverse amplitude, by the scalar difference equation with nonnegative onsite prices and a nonnegative bottom addition. Equivalently clip the profile to the ball of the initial radius, a contraction for all its difference costs. Parallel components have zero inward price. In particular the test with only one free top edge has variances
\[
                 v(g)=(\int D_{H,g})^{-1},\qquad
                 v_*=(\int D_\infty)^{-1}.
\]
All Fourier integrals use normalized measure. The variances are bounded above and below by positive constants by the outward tether and the upper bound \(D_\infty\le 1+L+1\).

For the fixed walk truncation, (2) and SEED71n (5) give
\[
           v(f_R)-v_* \asymp_H (R+1)^{-2}.                        \tag{3}
\]
Indeed integrate the upper bound \(C\sqrt\lambda\,e^{-(R+1)\lambda/12}\) in three dimensions. For the lower bound take \(\lambda\) between \(c_1/(R+1)\) and \(c_2/(R+1)\) with fixed small positive \(c_1<c_2\), and \(L\ge\lambda/2\). Its volume is at least \(c(R+1)^{-3/2}\) by the small-frequency coordinates \(2\sin(k_i/2)\). The omitted terms \(l=R+1,\ldots,2(R+1)\) in the walk series give \(f-f_R\ge c\sqrt{R+1}\) there and \(\alpha^{2H}\) is bounded below for fixed H. This proves (3). It gives no uniformity of the Wilson score supports as R grows.

For the massive sum expand
\[
 g_R(x)=\sum_{l=0}^R d_l^{(g)}(1-x/12)^l,\qquad
 d_l^{(g)}=\sum_j \frac{a_j}{12+t_j}
                                \left(\frac{12}{12+t_j}\right)^l .
\]
Then \(0\le g-g_R\le C_g e^{-b_g R}\) uniformly on \([0,12]\), with \(b_g>0\). The full g is bounded at zero, so \(g<f\) on an interval of positive frequencies. By (2) the characteristic modulus gap
\[
               e^{-v_*/2}-e^{-v(g_R)/2}
                          \ge e^{-v_*/2}-e^{-v(g)/2}>0            \tag{4}
\]
is uniform in R. This is where the second case differs from (3).

### 2. The localized Wilson argument for a positive walk polynomial

Use p for either \(f_R\) or \(g_R\). The conditional law has the exact deletion \(J_H\) with the added action \(\beta\mathcal B_p\). Set \(n=1+R\). In the estimates below a polynomial in n has a fixed exponent and constants independent of n for each chosen H and massive sum. Terms carrying a subscript R may instead have arbitrary fixed-order constants and will vanish in the regulator limit taken at **fixed** R.

The following facts are needed to reapply SEED71m.

1. The correction is fixed by each paired flip by SEED71n §2. The visible good event, the estimate of the reference orientation odds on every original prefix, and the use of the entire exposed link at each reveal are unchanged. At fixed correct orientation, transport each spatial column to the top along the fixed vertical paths. The correction at the bottom is unchanged by these independent site rotations, by covariance of its Dirichlet matrix. One may extend rotations by identity on the rest of the bottom cube. Work centrally, away from its sides.

2. In the column comparison the positive local squares of SEED71n §3 allow discarding every correction term meeting a moved column in the numerator. The comparison is between integrals with all untouched terms omitted from both. In the denominator refill as there, using caps of chord radius \(\beta^{-1/2}\) about the observed templates \(R_y\) on the free links. The cost added on the touched terms is at most
\[
       \beta\,{\rm poly}(n)\!
                \sum_{f:\ {\rm dist}(f,A)\le C n}|1-U_{f,H}|^2    \tag{5}
\]
for a ball A of columns, with \(U_{f,H}\) the bottom spatial plaquette in the trial filling. To see the polynomial dependence, the entries of the walk applied l times obey
\[
       |(T^l F)(x)|^2\le (T_I^l |F|^2)(x)
\]
by orthogonal transport and the substochastic scalar walk. The even squares and the two endpoints of each positive odd bond are controlled by these averages. Only terms with centers within \(O(n)\) of A can meet the moves. Summing over centers costs bounded scalar column sums, bounded bond multiplicity and at most \(\sum_{l\le R}d_l=O(\sqrt n)\) or \(\sum_{l\le R}d_l^{(g)}\le g(0)\). This proves (5) with room.

3. Each squared chord in (5) costs the template curvature and nearby squared distances to the templates. Inside A the new free squared distances are at most \(\beta^{-1}\). Outside A use the column telescope of SEED71m. With that note's notation, \(U_r=\sum_{y\in A_r}\beta E_{\rm ref} C_y\) for balls of radius r satisfies
\[
 U_r\le K_n\left[\sum_{y\in A_{r+b_n}}(1+\beta(P_y+K_y))
                              +U_{r+b_n}-U_r\right],               \tag{6}
\]
where \(b_n=O(n)\), \(1\le K_n\le C n^C\), and \(K_y\) denotes the local template curvature sum. The factor from the two Haar integrals is unchanged. To avoid ambiguity, \(C_y\) is the squared vertical column price including the top tether, and \(P_y\) is the squared tether when that edge is pinned, zero otherwise. The expectations can fix arbitrary lateral and vertical values. Equation (6) follows by conditional Jensen with the same half-retained vertical price as SEED71m §4.

Iterating by increments \(b_n\) to a margin proportional to s gives an envelope
\[
 L_y=C n^C\sum_z e^{-{\rm dist}(y,z)/(C n^C)}
                     [1+\beta(P_z+K_z)]
                        +C n^C\beta s^3 e^{-s/(C n^C)}             \tag{7}
\]
for \(\beta E_{\rm ref} C_y\) at central columns, increasing C if needed. Indeed \(K_n/(1+K_n)\le\exp[-1/(1+K_n)]\). The kernel in (7) has polynomial row and column sums by the cubic volume bound. Throughout, take n fixed before the regulator limit. The arbitrary side error vanishes if \(\log(2+\beta)=o(s)\). At original-law good histories the entire array of pin costs, including values of links that will be revealed, has the common \(O(s^3)\) envelope of SEED71m (8). This is an ordinary simultaneous face estimate. It does not assert that future links are read when computing an earlier forecast.

### 3. The reference score and packing price

Work on the infinite tangential lattice with one free top edge and the H inward layers, in the axial frames. The reference energy matrix A on free variables in a single color has interaction radius \(C n\). It contains the positive bottom curl form with multiplier \(p(\lambda)\). It has the same lower bound by vertical anchoring as in SEED71m (5), uniformly in n. Its upper bound is also uniform, since \(\lambda p(\lambda)\le\lambda f(\lambda)\le1\) in the full planar Fourier representation. Restriction to the free variables preserves the bound. The inverse entry at the top hole is \(v(p)\) by §1.

Take q terms in the geometric inverse series applied to the unit top source. The variation \(a_q\) and all its touched neighbors fit in radius \(C n(q+1)\) and
\[
                   \|A a_q-{\bf e}\|_2+
             |a_q({\bf e})-v(p)|\le C_H e^{-b_H q},\quad b_H>0 .  \tag{8}
\]
Choose spacing \(P_*\) large enough for those neighborhoods with their frame paths to be disjoint and for the original compact tests to fit. The patches are interior, so at fixed n,q the bottom Hessian there is exactly the infinite-lattice polynomial Hessian for all large s. In particular no derivatives are charged at the artificial boundary of C.

Use the one-link statistic of SEED71m §5, the color component of \(\sqrt\beta\,\operatorname{Im}((\bar V_x R_x^{-1})^2)/2\). With \(\phi_x\) the reference forecast of its unit-frequency exponential, on original good histories the averaged error satisfies
\[
 \frac1N\sum_{x\ {\rm holes}}
            \big||\phi_x|-e^{-v(p)/2}\big|
      \ \le\ C (n+q+P_*)^C e^{-b_H q}+o_{R,q,P_*}(1).             \tag{9}
\]
The small term here vanishes as \(\beta,s\to\infty\) with all three displayed parameters fixed. We give details of the transfer of SEED71m (9)–(12) to this action.

* For the conditional second moments in the template frame, (7) and the vertical telescope bound squared distances to the templates. The vertex frames use fixed coordinate paths and the squared template chords cost at most a polynomial in the patch radius times the local template curvature sum, by the loop fillings of SEED71m (9). Thus the expected squared counting norm of the scaled imaginary link field in the patch is bounded by a polynomial in the radius times the local sum of \(L_y+1+\beta(P_y+K_y)\). Averaged on the disjoint patches this is at most \(C(n+q+P_*)^C+o_{R,q,P_*}(1)\), by (7), the common true envelope and \(N\ge c s^3/P_*^3\). Here and in (9) the orientation error of SEED71m (6) is negligible.
* In the scaled left-rotation score at \(a_q\), the correction has first-order term obtained by applying its Hessian at identity to the scaled link field. The Hessian is the stated curl form because both curvature factors vanish there. Spatial transport into template frames acts by gauge on the bottom term. The polynomial reads only the chosen compact neighborhood. At fixed R and q, the Taylor remainder is bounded by \(C_{R,q}\sqrt\beta\) times the sum of squared chords in that neighborhood, using smoothness on a compact product and the local Taylor bound. Its forecast average vanishes by the previous estimate. This step does not require a uniform bound in R on higher derivatives. Known pin terms are fixed through the averaging over arbitrary lateral and vertical values. In particular the bottom Hessian adds no unknown boundary phase, since the variation and the entire interaction neighborhood are internal.
* The linear score error from replacing \(A a_q\) by the top source costs (8) times the counting norm just bounded. The derivative of the test has the same top coefficient as in (8) up to the fixed-patch chord error of SEED71m (10). The conditional characteristic equation with the predictable shift removed therefore gives (9). This application of Haar integration by parts takes place in the reference conditional law at the **actual** prescribed raw links, with earlier entire holes revealed. No empirical event is used to constrain its remaining integration variables.

For fixed R and \(p=f_R\), the positive modulus gap \(\Delta= e^{-v_*/2}-e^{-v(p)/2}\) is fixed by (3). Take the original compact approximation tolerance below \(\Delta/100\) as in SEED71m (13). Increase q, with spacing proportional to \(n(q+1)\) plus this fixed original support size. For sufficiently large fixed q the right side of (9) in the limit is below \(\Delta/32\). This proves (1) in the first case. In detail, the original average error is at most \(2\eta+o_{\Pr}(1)\) for tolerance \(\eta\), by the block forecast estimate. With high original probability at least half the conditional whole-link affinities then cost a factor at most \(1-\Delta^2/32\). The prefix square-root likelihood supermartingale starts with mean at most one even on the additional pins. SEED71m §6 gives the event and an exponent at least \(c\Delta^2/P_*^3\).

For \(p=g_R\) in the massive case, choose the original compact approximation once using (4), independently of R. For all sufficiently large **fixed** n use \(q=n\) and \(P_*\le C n^2\), with the constant large enough for all relevant supports. The leading error in (9) now tends to zero with n. For each such fixed n the same affinity argument gives an event \(E_R\) with
\[
       \mathbb P(E_R^c)=o_R(1),\qquad
       \mathbb Q_{g_R}(E_R)\le\exp(-c_* n^{-6}s^3),                \tag{10}
\]
where \(c_*>0\) is independent of sufficiently large n. No increasing-order Wilson forecast has been asserted.

### 4. Passing to the full massive action at one fixed order of comparison

A uniform deterministic price proportional to \(\beta s^3 e^{-b_gR}\) would fail at fixed R. We estimate the conditional normalizer instead. Write \(\lambda_{g_R}\) for the full conditional field trial before symmetrization, as in SEED71n (3). There is an event \(\mathcal G\) in \(\mathcal H_0\) with original probability tending to one, independent of R, on which
\[
 E_{\lambda_{g_R}}\!\left[\beta\sum_{f\ {\rm bottom\ in}\ C} c_f\right]
                           \le C_{H,g}(s^3+\beta s^2) .            \tag{11}
\]
Here C is the entire bottom vertex cube \([0,s-1]^3\). This estimate uses no pins of visible links beyond \(\mathcal H_0\).

To prove it, include **all** internal spatial edges of C through the stack in the conditional comparison, holding vertical links and all other variables fixed. Inward spatial links are free, and at the top every internal j edge is free. The other top edges are in O. The chart has no incidence with the moved links for large s. The gauge changes along vertical paths preserve the bottom action on C. The template loops again telescope to the exterior plane, and every tether of a pinned top edge uses O alone. Define \(\mathcal G\) by the bound \(C_0s^3\) on the sum of these pinned and template squared chord costs scaled by \(\beta\), with a sufficiently large fixed \(C_0\). Only actual plaquettes of bounded multiplicity occur, so SEED41e (3) gives the desired probability.

Apply the moment comparison of SEED71m §4 to the exponential of **half** the scaled bottom face price \(\beta\sum c_f\). In its numerator the remaining bottom prices are nonnegative and can be dropped, as can the full positive correction, leaving the vertical and tether integrals. The denominator uses Haar caps of radius \(\beta^{-1/2}\) about each column template. The ordinary internal costs there are \(O_H(s^3)\) in the exponent on \(\mathcal G\). All touched ordinary squares crossing a side have total cost \(O_H(\beta s^2)\) by their count and compactness. There is no bottom continuation. On this filling the extra bottom cost is at most
\[
          \beta\mathcal B_{g_R}\le
               \beta g(0)\sum_{f\ {\rm bottom\ in}\ C}c_f
                 \le C_{H,g}s^3 .
\]
Indeed \(|\operatorname{Im}U_f|^2\le2c_f\) and the spectral norm is bounded by \(g(0)\). The number of integrated free spins is the same in both Haar estimates, canceling the \(\beta^{-3/2}\) powers. Jensen gives (11) uniformly before averaging the verticals and the side data.

By spectral order at every field,
\[
  0\le\beta(\mathcal B_g-\mathcal B_{g_R})
           \le C_g e^{-b_gR}\beta\sum_{f\ {\rm bottom\ in}\ C} c_f .
\]
At each good history the ratio of the unnormalized weights is at most one. Jensen and (11) give a lower bound on the mean of that ratio under \(\lambda_{g_R}\). Consequently, also after symmetrization,
\[
    \frac{d\mathbb Q_g}{d\mathbb Q_{g_R}}
        \le\exp\{ C_{H,g}e^{-b_gR}(s^3+\beta s^2)\}
                                 \quad\text{on }\mathcal G .       \tag{12}
\]
Choose one large fixed R such that \(C_{H,g}e^{-b_gR}(1+\sup\beta/s)<c_* n^{-6}/2\) on the eventual sequence. Apply (12) to \(E_R\cap\mathcal G\) in (10). This proves (1) for the full massive resolvent law. The indicator of the good history is essential for the exponential alternative probability.

### 5. Scope of the obstruction

With \(m=E_{\rm W}[S\mid B,D_\partial]\) evaluated on the exposed assignment, use the normalized signed moment \(\mathcal T_g\) of SEED71n (7). For \(0<c'<c\), that note's (8) gives
\[
         E_{\rm W}|m|\le o(1)+
                 \Pr\{\mathcal T_g>e^{c's^3}\}+e^{-(c-c')s^3/2}.
\]
Replacing m by one shows the unsigned moment exceeds \(e^{c's^3}\) with probability tending to one. The positive cost and the forecast mismatch say nothing by themselves about how strongly the sign cancels.

## Not done / not checked

**GAP:** The actual signed probability above is open. For the exact massless f the uniform variance gap (4), bounded \(g(0)\) and exponential tail needed for (12) are all unavailable. No result about increasing H or an increasing number of poles is inferred. At fixed parameters take the cutoff on \(s=\lceil L_{\rm phys}/a_{\rm lat}\rceil\) with the stated growth conditions, then the original outer returns. No full-mask or physical gap claim follows.

## Resume here

For the massless action the exact price of replacing a long walk tail involves the spectral measure of the actual curvature under the truncated law. A bound based solely on the lowest allowed eigenvalue loses the finite-order comparison at fixed physical width.
