# YM-SEED71pc. A common test outside the compensated cube

## Result

The bottom correction in SEED71n only reads one cube. The deleted step extends across the entire torus. A test moved sideways on the same high time plane sees the free end of the collar for **every** multiplier on that cube, including the exact massless multiplier. It works even when the comparison is given the original joint law of all readings except the test links.

Use SEED71m–n with one active spatial coordinate j, fixed \(H\ge1\), and \(\beta,s\to\infty,\ \log(2+\beta)=o(s)\). Write \(\mathbb P\) for the true observed Wilson law, including \(\mathcal H_0=\sigma(O,B)\) and the layer readings \(\bar V_r=\xi_r V_r\). Use the SEED71n references \(\mathbb Q_g\) with the same outer law, deleted step and center signs. We may take **any** nonnegative finite Borel spectral multiplier g bounded on the finite-volume spectral interval of SEED71n (2), with no common bound or range requirement. This includes zero, \(f\), and \(f_R\) at arbitrary orders.

There is a single visible event E and a deterministic list of \(N\ge b_H s^3\) test links such that, with \(\mathcal J_0\) the observation of everything in this experiment except these N links,
\[
       \mathbb P(E^c)=o(1),\qquad
       \mathbb Q_g(E\mid\mathcal J_0)\le e^{-c_H s^3}
                     \quad\text{almost surely for every g}.       \tag{1}
\]
The same bound holds after giving the reference the true \(\mathcal J_0\) marginal, or mixing such continuations. Section 4 records the corresponding log comparison at the order of SEED71p and a sufficient signed entropy test. This supplies a common separation rate at those orders. It leaves the signed upper estimate open.

## Labels

**Conjectured** pending independent review. **Source-claims** for the conditional forecast and concentration estimates in SEED71i–m and the cost estimates in SEED71p–pb. The PI and an author-side reader also checked the translated geometry and the possibility of a common test. The PI suggested extending the log comparison to all masks with few missing edges per partial level. Paper only.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in SEED71-actual-pins SEED71d-blanket SEED71i-odd-kernel SEED71j-product-reference SEED71l-memory SEED71m-collar SEED71n-compensation SEED71p-averaged-frames SEED71pb-visible-price
do
    git show 3f840b817:"$N/YM-$f.md" | grep -n '^#'
done
~~~

### 1. Move the observations and their supports

Write h for time minus \(2s\) and a,b for the two spatial coordinates other than j. The positive j links on \(h=0\) with
\[
   0\le x_j<s,\qquad -s\le x_a,x_b<2s
\]
belong to V by SEED71d §2. On this plane a hole means an entire j link whose exposed value has yet to be revealed. Use the rectangular regions
\[
\begin{array}{c|cc}
 & x_a & x_j,x_b\\ \hline
 \text{centers}&[-3s/4,-s/4]&[s/4,3s/4]\\
 \text{enlargement}&[-7s/8,-s/8]&[s/8,7s/8]
\end{array}
\]
intersected with the lattice. Every fixed support at a center fits eventually. The enlargement is separated by order s from the edge of the high-plane rectangle and from the bottom cube \(C=[0,s-1]^3\) in the a direction. These sets are on a common lift of the \(4s,8s,8s,8s\) torus.

At negative h of fixed magnitude all local anchors in the enlargement are in F. Indeed the time cell has offset \(+1\), the spatial cells are neighbors of the target or the target itself in each coordinate, and the earlier P pins have time offset zero. The boundary chart reads only the target and those earlier pins. At \(h=0\) all local links other than the longitudinal visible ones belong to O, including the outward time links. The three-edge detour \(R_x\) of a top edge through \(h=1\) uses only O. Thus the original one-hole score support, cycles and paths through the outward plane have the geometry of SEED71m §6. The reference uses the same top pins and vertical frames, with the last time bond removed below \(h=-H\).

Pack the centers with a sufficiently large fixed spacing p, chosen below. The count is \(N\ge c s^3/p^3\) and there are at most \(s^2/100\) holes at any level \(x_j=r\). Start with \(\mathcal J_0\) and add the entire exposed links in a fixed order, using \(\mathcal J_i\) after i steps.

For each r take the retained pure exterior faces \(\mathcal A_r\) of SEED71m §3 with exactly one visible edge, on level r. Estimate \(\hat\xi_r\) by the sign of their exposed real-trace sum omitting faces hitting any hole. Use a fixed tie convention. Let D require that each such sum has absolute value at least \(|\mathcal A_r|/3\). This is an initial observation. Recall \(|\mathcal A_r|\ge9s^2\). By the original simultaneous softening and the count of at most six faces per hole, D holds and all orientations are correct under the original augmented law except with probability
\[
                       \epsilon_s=s e^{-c\beta s^2}.
\]
On D, the reference posterior probability of an incorrect orientation relative to the estimates is at most \(\epsilon_s\) at every prefix, decreasing c if necessary. Indeed paired flips preserve the correction on C by site-center invariance. After the paired change of variables the only sign weights are the pure outer sums of SEED71m (6), and every completion keeps the oriented sums above \(|\mathcal A_r|/4\). The bound is uniform in g. An orientation estimate is used in the tests and in the proof. The observations in the conditioning remain unchanged.

### 2. A real test with two forecast bounds

Use
\[
  v_\infty=(\textstyle\int D_\infty)^{-1},\quad
  v_H=(\textstyle\int D_H)^{-1},\quad
  a_\infty=e^{-v_\infty/2},\quad a_H=e^{-v_H/2},\quad
  \Delta=a_\infty-a_H>0
\]
from SEED71m (3)–(4). These are the one-hole values with every other local top edge pinned. Fix a unit color e. For the i-th hole at x put
\[
 X_i=\tfrac12\sqrt\beta\, e\cdot\operatorname{Im}
                       ((\bar V_x R_x^{-1})^2),\qquad
 Z_i=\cos(X_i-B_i) .
\]
Here \(B_i\) is the real pinned-cycle proxy constructed as follows. Take the SEED71m §6 compact single-hole decomposition of the unit outward face \(t=da'+b'+g'\) with \(\|g'\|_{\ell^2}\le\eta\), \(a'\) on free links and \(d^*b'\) on pinned links. Express the latter finite divergence-free flow as a combination of cycles in the pinned graph by a spanning forest. Route them to the root at the top hole tail through \(h=1\) using O. Use the same combination of the scaled imaginary e components of the based holonomies, replacing pinned visible links by \(\hat\xi_r\bar V\). Choose p so the fixed support and all paths miss all other holes. Thus \(B_i\) is \(\mathcal J_0\)-measurable.

Under the original law the conditional characteristic estimate **before taking modulus** in SEED71l (7), specialized as in SEED71m (13), gives
\[
 \frac1N\sum_i E_{\mathbb P}[Z_i\mid\mathcal J_{i-1}]
                             \ge a_\infty- C\eta-o_{\Pr}(1).        \tag{2}
\]
For clarity the linearized proxy subtracts the \(b'\) term. Integration by parts against the free \(a'\) in the original field then gives the frequency-one characteristic function of \(X_i-B_i\) with error bounded by \(C\eta+E[|F_e(g')|+D_i'\mid\mathcal J_{i-1}]\), with \(\|D_i'\|_2=o(1)\). The variation misses all previous readings and the orientation reserve. The square in \(X_i\) removes the auxiliary sign exactly. A wrong proxy orientation costs \(O_{b'}(\sqrt\beta)\) only on the stated exceptional event. The block projection argument of SEED71j (8),(12) bounds the averaged conditional absolute residual by \(\eta+o_{\Pr}(1)\), using the ordinary fixed-support squares and their vanishing covariance at unbounded separation. The translation preserves the fixed packing and support hypotheses. Taking real parts proves (2).

For the comparison, condition on the estimated orientation on D. The internal spatial links in the enlargement can be integrated with the vertical and lateral variables fixed. Every compact test variation and every column comparison up to the side of this enlargement leaves the entire bottom correction constant. In particular no derivative of g, uniform truncation in g, or limit through orders is needed. The integral inside has the free end of SEED71m §4. Conditional values outside may depend on g arbitrarily. The linearized shift in SEED71m (10) is determined by the known top entries and templates, independent of the extra vertical and lateral variables. Thus the **complex** reference estimates can be averaged over those variables before taking the modulus as in SEED71m (12).

Here are the precise bounds needed from that estimate. In the enlargement let
\[
 J_y(i)=1+\beta(P_y(i)+K_y),\qquad
 L_y(i)= C_H\sum_z e^{-c_H{\rm dist}(y,z)} J_z(i)
                                   +C_H\beta s^3 e^{-c_H's}.
\]
\(P_y(i)\) is the squared top chord to the template when pinned just before step i, with the estimated orientation, and zero otherwise. \(K_y\) is the sum of incident squared template plaquette chords. Use a fixed one-step margin for the templates. The convolution is over the enlarged region. For patch radius parameter q, independent of the multiplier order, write \(\mathcal S_i\) for the sum on the \(C(q+1)\) test patch. Then on D,
\[
 E_{\mathbb Q_g}[Z_i\mid\mathcal J_{i-1}]
 \le a_H+
   \left[C_H e^{-c_H q}(1+q)^{C_H}+C_{H,q}\beta^{-1/2}\right]
                   (1+\mathcal S_i(J(i)+L(i)))+2\epsilon_s.        \tag{3}
\]
Indeed a predictable unit phase, including subtraction of \(B_i\), cannot raise a real part above the modulus. The other orientations cost at most \(2\epsilon_s\). The expression \(L_y(i)\) bounds the expected scaled column price for central columns by the local comparison (7) of SEED71m, using the order-s margin. The compact inverse tail and score errors there give exactly the two coefficients in brackets. All constants are uniform in g because the moved variables miss C even at the last depth.

### 3. One event for all multipliers

Let \(J_y^*\) be the terminal version of \(J_y(i)\) using every top edge with the same initial orientations. Impose the **observable** budget
\[
                 D^*=D\cap\{\textstyle\sum_y J_y^*\le C_0s^3\}.
\]
For sufficiently large fixed \(C_0\), \(\mathbb P(D^*)\to1\) by SEED71m (8) on the translated region. On correct orientations the tether and template costs are ordinary plaquettes of bounded multiplicity. On \(D^*\) every prefix cost is at most the terminal one. Take p proportional to \(1+q\), with a sufficiently large factor, and q large enough to accommodate the original fixed supports. By disjoint patch summation and summability of the exponential kernel, on every such terminal reading
\[
       \frac1N\sum_i (1+\mathcal S_i(J(i)+L(i)))\le C_H p^3+o(1).
\]
The error from the sides tends to zero by \(\log(2+\beta)=o(s)\). The terminal budget is used only for this pathwise upper bound. Forecasts use the actual prefixes.

Choose \(\eta\) sufficiently small that (2) is at least \(a_\infty-\Delta/8\) with probability tending to one. With that support fixed, choose q large so the exponential in (3) pays its polynomial and \(p^3\), then take the regulator limit. The average reference forecast on \(D^*\) is at most \(a_H+\Delta/8\) for all sufficiently large regulators. Set
\[
                 E=D^*\cap
            \{\textstyle\sum_i Z_i\ge N(a_\infty+a_H)/2\}.          \tag{4}
\]
Under either law the differences of \(Z_i\) from their own forecasts are martingale differences of conditional range length at most two. Their sum has either one-sided tail at \(N\Delta/4\) at most \(\exp(-N\Delta^2/32)\) by the conditional exponential bound, also given \(\mathcal J_0\). Under \(\mathbb P\) apply the lower tail on the paths with the stated forecast lower bound, adding the probability of failing that bound and \(\mathbb P((D^*)^c)\). Under the comparison the event E itself forces the upper deviation. This proves (1). Conditioning the reference on \(D^*\) in advance would not justify this calculation.

For example, write \(\widehat{\mathbb Q}_g\) for the measure with the true marginal on \(\mathcal J_0\) followed by the \(\mathbb Q_g\) conditional law of the holes. Equivalence at finite volume transfers the conditional upper bound to the true initial readings. Both \(\widehat{\mathbb Q}_g\) and \(\mathbb Q_g\) satisfy the same unconditional bound, as do arbitrary ordinary mixtures. A version of the same statement holds for a finite list selected by initial data, since the corresponding conditional bounds hold on a common set of full initial measure.

### 4. Compatible likelihood and entropy scales

In the range of SEED71pb (1) there is an extension of that bound with rate \(a_0\) to **all** masks where each layer is either empty or misses at most \(s^2/100\) edges. There can be s partial layers. On the original event that all complete unflipped pure outer face sums exceed \(|\mathcal A_r|/2\), the estimate of orientation based on each nonempty reading is correct simultaneously. Every completion retains the same strong preference under the comparison. Thus the posterior probability of the supplied true representatives on all read layers is at least \(1-\epsilon_s\). For the projected log cost \(J_I\) of SEED71pb (2), this gives
\[
  J_I\le -\log(1-\epsilon_s)+E_{\lambda_{f_R}}[Y\mid
                        \mathcal H_0,V_I=V_I^{\rm true}]
\]
on that original event. Take the maximum of the rightmost expectations on the original sample, drawing the raw kernel at just the supplied pins as in SEED71pb §1. Here (5) there has no wrong pins and the stopping surfaces in (6) are only the original cube sides. The free top count may vary in both integrals, with equal cap powers. Thus (7) there holds with rate \(a_0\). On the exceptional event of probability at most \(\epsilon_s\), use \(0\le J_I\le C\beta s^4\) by SEED71n (6). This proves the extension, including the empty mask, since \(\beta s\epsilon_s=o(n^{-1/2})\).

In particular if \(w_g=d\mathbb Q_g/d\mathbb P\) and \(\hat w_g=d\widehat{\mathbb Q}_g/d\mathbb P\) on terminal observations, then
\[
 \hat w_g=\frac{w_g}{E_{\mathbb P}[w_g\mid\mathcal J_0]},\qquad
 E_{\mathbb P}\left|\log(\hat w_f/\hat w_{f_R})\right|
                          \le C_H s^3 a_0.                         \tag{5}
\]
The log on the left is \(J_{I_0}-J_{\rm full}\) with \(I_0\) the initial visible subset. All prefixes of this hole experiment obey the same maximum comparison with the initial subtraction.

Take a common measurable \(0\le z\le1\), \(t=E_{\mathbb P}z\), \(z_0=E_{\mathbb P}[z\mid\mathcal J_0]\). With zero contribution where \(z=0\), define the conditional entropy
\[
              D_g^c(z)=E_{\mathbb P}
                      z\log\frac{z}{z_0\hat w_g}.                  \tag{6}
\]
This is the mean, weighted by \(z_0\), of the conditional KL of the z-tilted true law of the holes against the reference continuation. It is nonnegative. Equations (1) and (5) give
\[
 \begin{split}
 D_g^c(z)&\ge c_H s^3(t-\mathbb P(E^c))-\log2 ,\\
 |D_f^c(z)-D_{f_R}^c(z)|&\le C_Hs^3 a_0 .                           \tag{7}
 \end{split}
\]
Apply binary data processing at fixed initial readings for the first line, using the conditional reference bound in (1), and integrate. For the second line subtract the two log integrands. The first line holds for all stated g. The second uses the extra parameter range of SEED71p.

In particular, for \(z=m^2\) with the **original** connector forecast of SEED71i evaluated on the assignment, \(D_g^c(z)=o(s^3)\) suffices for \(E_{\rm W}|m|\to0\). Its square does not depend on the representative signs. For the issued coupling, \(n=\lfloor\beta^{2/45}\rfloor\) and \(s=\lceil L_{\rm phys}/a_{\rm lat}\rceil\), SEED71p §6 gives \(a_0=O(\beta^{-1/45})\) on the test torus. The entropy criterion is then transferable between these two choices of g. Take the cutoff at the fixed issued index before the original outer returns.

## Not done / not checked

**GAP:** This exposure separates every correction confined to the specified cube because it leaves a macroscopic part of the deleted boundary untreated. A correction on the whole high plane is outside the calculation. Neither the rate nor the comparison of log densities gives the small signed cost in (6). No physical spectral estimate follows.

## Resume here

Bound (6) from above by pricing each conditional visible link under the original raw data. Keep the sign weight through the resulting predictable conditional KL sum.
