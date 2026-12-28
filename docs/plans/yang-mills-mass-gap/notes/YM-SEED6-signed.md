# YM-SEED6. Keeping the Wilson force subtraction at 49 Laplace nodes

## Result

For the first mask of SEED2 the intermediate binary cost B of SEED4 admits a positive approximation Q by **49 tilted variances**. The number of nodes is independent of the cutoff, coupling, skin size and likelihood range. With the high-heat allowance \(\eta=10^{-6}\),
\[
 \frac{399}{400}\left(B-\frac{B+\eta}{108}\right)
       \le Q \le \frac{401}{400}B .                                 \tag{1}
\]
In particular \(Q\le11\cdot10^{-6}\) suffices for the first optimal mean-affinity budget. There is no estimate here that Q is that small.

The error in (1) multiplies the **signed result after subtraction**. Estimating the two large terms separately with this relative accuracy would not work. Sections 4–6 give a finite upper test with conditional Wilson updates, an extension to approximate likelihoods, and a way to propagate the same variances through intermediate shells. The latter starts below \(26r\) for an inner skin of cycle rank r, uniformly for \(\beta\ge1\). Section 7 tests the need for cancellation.

## Labels

**Conjectured** pending independent review. **Source-claims** for earlier results. Paper only. No acquisition, code validation or proof assistant run.

## Evidence and dependencies

SEED4 at 87a1416d0 with clarification 51ce10b78 supplies the exact heat identity and both ends of the interpolation. SEED5 at 075e8235a gives the Laplace square, the one-field majorant and the local-fit obstruction. R13 uses a gauge tree for information. R552cl propagates conditional scores by projection. SEED3 uses forks for the shell tensor. The scalar heat identity, annular argument and controls below benefited from three parallel same-family paper analyses. They are part of the derivation here, without independent review status.

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
git show 075e8235a:"$N/YM-SEED5-middle.md" | sed -n '27,64p'
git show 075e8235a:"$N/YM-SEED4-first-mask.md" | grep -n '512\|G_0'
git show 075e8235a:"$N/YM-R13-boundary-information.md" | head -26
git show 075e8235a:"$N/YM-R552cl-angular-memory.md" | head -68
~~~

### 1. Which law is tilted

Use ordinary periodic SU(2) with weight \(\exp(-\beta\sum_f P_f)\), \(P_f=1-\operatorname{ReTr}U_f/2\), against product probability Haar on positive links. Use sides \(4s,8s,8s,8s\), integer \(s\ge8\), \(\beta\ge1\), and no earlier neighbor pins. Skin \(\partial_k\) consists of the positive links anchored on the one-anchor boundary of \([-k,s-1+k]^4\). Take \(X=\partial_i,\ Y=\partial_j\), \(0\le i\le\lfloor s/4\rfloor,\ \lceil3s/4\rceil\le j\le s\). Observe Z by diffusing X for time u with independent round \(\Delta/2\) heat. Write \(\nu\) for the true marginal of Y, \(p_y,p\) for the conditional and marginal densities of Z. At a fixed z put
\[
 t=t_y=p_y/p,\quad b=t_{y'},\qquad v_y=\nabla\log t_y,\quad
 \pi_z(dy)=t_y\nu(dy).
\]
Here \(\pi_z\) is the true posterior of Y. Use \(E_0\) for integration against \(p(z)\,dz\,\nu(dy)\nu(dy')\). With \(k(t,b)=2t^2b^2/(t+b)^3\) one has
\[
 G_u=1-E_0\,\frac{2tb}{t+b},\qquad
 -G'_u={\cal E}_{ij}(u)=E_0 k(t,b)\|v_y-v_{y'}\|^2 .
\]
This is the binary experiment of SEED5 (1). For the predetermined distribution of i,j define \(\langle f\rangle=E_{i,j}\int_{u_0}^U f_{ij}(u)\,du\), where
\[
 u_0=\frac{\eta}{18\beta n_*},\qquad n_*=108s^3,\qquad
 U=\max\left(\tfrac{26}3\log2,\
 \tfrac{126\log2+\log(n_*/(\eta\beta^2))}{12}\right).
\]
Thus \(B=\langle{\cal E}\rangle\), \(G_U\le\eta\), \(G_0-G_{u_0}\le\eta\) for each pair of skins in the last two inequalities.

At Laplace parameter \(l>0\) define
\[
 M_l=\int t^2 e^{-lt}\,d\nu,\qquad
 \mu_l(dy)=t^2 e^{-lt}\nu(dy)/M_l .
\]
All these quantities depend on z. The exact signed integrand after the y averages is
\[
 \int_0^\infty 2l^2 M_l^2\operatorname{Var}_{\mu_l}(v_Y)\,dl.        \tag{2}
\]
Variance means expected squared Euclidean norm about the mean. Expanding it retains precisely the subtraction of SEED5 (2) at \(c=\nabla\log p\). Indeed the subtracted vector before squaring is
\(\int t^2e^{-lt} v_y\,d\nu=\nabla\int r_l(t)\,d\nu\), where \(r_l'(t)=t e^{-lt}\). Equivalently, put \(F(l,z)=\int e^{-lt}\,d\nu\). The integrated subtraction at z is
\[
 2\int_0^\infty \|\nabla\partial_l F\|^2\,dl .
\]
To see this, l times the vector is \(\nabla\partial_l F-\nabla F/l\). Its square differs from \(\|\nabla\partial_l F\|^2\) by \(-\partial_l(\|\nabla F\|^2/l)\). The endpoints vanish by \(\int t\,d\nu=1\) and the fixed-regulator positive lower bound on t. No uniform lower bound on t enters (1).

### 2. A positive discretization of the whole difference

Let \(h=\log2,\ l_d=2^d,\ -24\le d\le24\). Define
\[
 k_{49}(t,b)=h\sum_d l_d^3 t^2 b^2 e^{-l_d(t+b)},\qquad
 Q=\left\langle E_0 k_{49}(t,b)\|v_y-v_{y'}\|^2\right\rangle .
                                                                    \tag{3}
\]
This is (2) summed with weights \(h l_d\) and integrated against the marginal p and the middle times. A vector shared by the two alternatives cancels at **every** node. In particular, a common nonlocal rectangle response of the kind tested in SEED5 does not need a small norm.

For \(x=t+b\) the ratio \(k_{49}/k\) is \(h\sum_d (l_dx)^3 e^{-l_dx}/2\). We claim
\[
 \frac{k_{49}}k\le1+\frac1{400}\quad(x>0),\qquad
 \frac{k_{49}}k\ge1-\frac1{400}\quad(2^{-20}\le x\le2^{21}).       \tag{4}
\]
Here is a direct error proof. Periodize \(g(w)=\exp(3w-e^w)/2\) on the log axis as \(h\sum_{d\in\mathbb Z} g(w+dh)\). Its mean is \(\int_{\mathbb R}g=1\) by the elementary gamma integral. The coefficient at integer m is the Fourier integral of g at \(2\pi m/h\). Shift the line by \(-i\,\operatorname{sign}(m)\pi/3\) for \(m\ne0\). The absolute integral of g on that line is 8 by substitution, and the vertical ends vanish by exponential decay on the left and faster decay on the right. The sum of absolute nonconstant coefficients is at most
\[
        \frac{16}{\exp(2\pi^2/(3h))-1}<\frac1{500},
\]
using \(2\pi^2>39h^2\). The continuous periodization has this absolutely convergent Fourier series. Evaluate at \(w=\log x\).

The omitted terms are positive. On the interval in (4), \(2^{-24}x\le1/8\), so the lower omitted tail is at most \(h(1/8)^3/14<1/8192\). The upper omitted tail starts at \(2^{25}x\ge32\) with successive ratio at most \(8e^{-32}\). Its bound \(h32^3e^{-32}/[2(1-8e^{-32})]\) is below \(1/8192\). This proves (4).

### 3. The likelihood tails cost a fraction of the same binary budget

At fixed z let \(0<\delta<1\) and exclude \(x<\delta\) or \(x>2/\delta\), writing T for their union. The estimate \(k(t,b)\le(8/27)\min(t,b)\) follows by optimizing the ratio in each variable. It gives
\[
 \int k(t,b)1_T\,d\nu(y')\le (8/27)\sqrt{\delta}\sqrt t.            \tag{5}
\]
For \(t\le\delta\) use t throughout. For \(t\ge1/\delta\) use \(\int b=1\). Between these thresholds only the upper exclusion can occur and it requires \(b>1/\delta\). Its probability is at most \(\delta\), so the integral divided by \(8/27\) is at most \(\min(t\delta,1)\).

Let \(H_u=1-E_0\sqrt t\). Integration by parts in the two heat equations gives
\[
 -H'_u=\tfrac18 E_0\sqrt t\,\|v_y\|^2,\qquad 0\le H_u\le G_u .
\]
For the second comparison use concavity of the square root in the marginal p followed by the binary affinity bound in SEED4 §1. By symmetry, \(\|v_y-v_{y'}\|^2\le2\|v_y\|^2+2\|v_{y'}\|^2\) and (5), the **integrated** excluded part of B is at most
\[
 \frac{256}{27}\sqrt{\delta}\ E_{i,j}(H_{u_0}-H_U)
       \le\frac{256}{27}\sqrt{\delta}\ (B+\eta).                    \tag{6}
\]
This use of separate forces is confined to the excluded tails and uses the full marginal score in \(v_y\). With \(\delta=2^{-20}\) the factor is \(1/108\). Combining (4) and (6) proves (1).

In particular any upper certificate \(Q\le Q^+\) gives
\[
             B\le \frac{108}{107}\frac{400}{399}Q^+
                           +\frac{\eta}{107}.                       \tag{7}
\]
With \(\epsilon=1/150000\), \(Q^+\le11\cdot10^{-6}\) makes (7) at most \(2\epsilon-\epsilon^2-2\eta\). The alternative \(Q^+\le1.3\cdot10^{-6}\) makes it at most \(\epsilon/2-2\eta\), the SEED3 sufficient version. These are tests only for the first type.

### 4. A finite conditional upper test

Draw z from p, then **two independent Wilson fields conditional on this z**. The second reading therefore has law \(\pi_z\), just like the first. For each field take two conditionally independent runs of the same transition from that field, preserving Y and stationary for the actual field given z,Y. A finite sequence of exact conditional heat baths suffices for the inequality, including the observation factors. Let \(S_1,S_2\) be the full original X forces on the two outputs, and \(S'_1,S'_2\) those from the other starting field. All run randomness is independent conditional on the starts. The original force is the vector of left derivatives of \(-\beta\sum P_f\) at the X links. Its conditional expectation is \(a_y=\nabla\log p_y\) by SEED4 (5).

Put \(L(t,b)=k_{49}(t,b)/(tb)\). With expectation over this new experiment an upper certificate is
\[
 Q^+=\left\langle E\left[
 L(t,b)\left\langle S_1-S'_1,S_2-S'_2\right\rangle_{\rm Eucl}
 \right]\right\rangle .                                            \tag{8}
\]
Given the starts, the inner product averages to the square of the difference of the transition means. Given z and both outer readings, the transition means have expectations \(a_y,a_{y'}\) by stationarity. Jensen gives the upper bound since \(v_y-v_{y'}=a_y-a_{y'}\) and \(t b\) is the double change of law. The excess is exactly the weighted sum of the two conditional variances of the transition means. An exact independent refresh at fixed z,Y gives equality. The individual inner product can be negative. An insufficiently mixed transition can give an inconclusive upper bound. The two starting fields must have the prescribed law, including independence given z.

This test also tolerates a **certified** likelihood approximation. Suppose \(|\log\widehat t-\log t|\le\lambda\le\log2\) throughout, with \(\widehat t\) a fixed function of the observations at that regulator and time. Replace L in (8) by \(L(\widehat t,\widehat b)\) only, calling the result \(\widehat Q^+\). Keep the field laws exact. Then
\[
 B\le \frac{72}{71}\frac{400}{399} e^{3\lambda}\widehat Q^+
                     +\frac{\eta}{71}.                             \tag{9}
\]
Indeed the log partials of \(k/(tb)=2tb/(t+b)^3\) with respect to the two log arguments are \(1-3t/(t+b),1-3b/(t+b)\), with absolute sum at most three. Use \(\delta=2^{-19}\) in (6), whose factor is now below \(1/72\). On the retained region the perturbed sum still lies in (4). Thus the perturbed L dominates \((399/400)e^{-3\lambda}k/(tb)\) there. Apply this comparison **after** taking the conditional branch expectations. Equation (9) would not follow by multiplying a signed sample by a lower bound for its weight.

### 5. Moving the same centered variance through actual annuli

Here is a second route to bounding Q. Take nested single skins
\(H_1=\partial_{i+2},\ldots,H_m=Y\) in increasing order. Intermediate choices may skip layers. Work first at fixed z,u,i,j. Write S for the original X force and set
\[
 A_k=E[S\mid Z,H_k].
\]
The six staples at an X link use anchors within one of its anchor. Consequently S and the observation factors are strictly inside \(H_1\). Each skin separates the strictly inner anchors from the strictly outer ones, by the coordinate range of a plaquette. In the posterior given z, form a new law by multiplying by \(t_Y e^{-l t_Y}/M_l\). Its Y marginal is \(\mu_l\). The multiplication depends only on Y at fixed z. All reverse conditional laws of the interior given a skin, including the X force means, are unchanged. In this tilted law,
\[
                 E_l[A_k\mid H_{k+1}]=A_{k+1},\qquad A_m=a_Y .
\]
The observation z is held fixed in this display. For \(k+1<m\) this uses shielding of the farther Y by \(H_{k+1}\), and at \(k+1=m\) the multiplier is itself fixed.

Let
\[
 V_k=\left\langle 2h\sum_d l_d^3
                E_{p}\!\left[M_{l_d}^2
                \operatorname{Var}_{l_d}(A_k\mid Z)\right]\right\rangle,
 \quad
 w_{49}(z,t)=\frac2t\int k_{49}(t,b)d\nu(y').
\]
Here \(E_p\) averages Z only and the inner variance uses the tilted field law. Use a common number m of steps over i,j, repeating the final skin if necessary. Total variance and undoing the tilt give
\[
 V_m=Q,\qquad V_k-V_{k+1}
    =\left\langle E\,w_{49}(Z,t_Y)\|A_k-A_{k+1}\|^2\right\rangle .
                                                                    \tag{10}
\]
The last E uses **one actual field and its noise**. Indeed the tilt density cancels one factor of M, leaving \(2h\sum_d l_d^3 M_{l_d}t_Y e^{-l_dt_Y}=w_{49}\). Centering in \(V_k\) is always with respect to the same tilted ensemble as at the endpoint. Replacing Y by the current skin in that tilt would change (10).

One can bound the right side from below by local updates. Given the exterior including \(H_{k+1}\), preserve the true conditional interior law with z fixed by a positive semidefinite Markov operator, for example one exact block heat bath touching \(H_k\). Call the two \(H_k\) readings H and H'. Then
\[
 V_k-V_{k+1}\ \ge\
 \tfrac12\left\langle E\,w_{49}(Z,t_Y)
                      \|A_k(Z,H)-A_k(Z,H')\|^2\right\rangle .       \tag{11}
\]
The weight is fixed during this update. The conditional mean is \(A_{k+1}\) by shielding. Expanding the square about it leaves a nonnegative one-step correlation to subtract. For any vector probe D of the two readings and the held data, replace the squared difference inside (11) by
\(2\langle S_H-S_{H'},D\rangle_{\rm Eucl}-\|D\|^2\)
in expectation. Draw **fresh** forces inside the corresponding \(H_k\) pins with z fixed, conditionally independent of the construction given the indicated pins and z. Completing the square proves the lower test. The force from the old history can be biased after observing H'. There is no claim that a small block update exposes a fixed fraction of (10).

### 6. A Wilson bound on the starting cost

Let r be the cycle rank of the endpoint graph of X, and \(r_*\) its maximum over the allowed i. At fixed skins,
\[
                    I(X;H_1)\le21r\qquad(\beta\ge1).               \tag{12}
\]
Information is in nats. We include the geometry because a redundant Haar coordinate count would leave a spurious \(\log\beta\) factor.

The graph is connected. Translation puts its cube at \([0,m_0-1]^4\) with \(m_0=s+2i\). Under independent Haar on its links there are r independent Haar plaquette products in the graph. Construct the graph one edge at a time, attaching a fresh vertex by a tree link or adding a chord with an elementary square whose three other links are present. A chord produces a fresh Haar holonomy conditional on the preceding links. The following order works.

* Use the fourth coordinate for height. First build the full bottom spatial cube. For a full grid this construction proceeds by dimension, starting with a line. From a complete layer attach every vertex of the next layer by its normal link, then fill each tangential link by its square with the preceding layer.
* Ascend in the fourth coordinate on the spatial boundary only, including the top rim. Each copy of the spatial boundary attaches by the normal links and then the squares for its surface edges.
* Complete the top spatial cube. Label its axes \(x_1,x_2,x_3\). Its boundary is complete. For \(x_1=1,\ldots,m_0-2\) attach the missing interior vertices from the preceding plane by direction 1. Fill the missing edges in directions 2 and 3 by squares to that plane. The direction-1 links on the transverse boundary are already present. The last direction-1 links into the far face over interior transverse points are chords. Add them in order of increasing transverse distance from the rim. Each uses a neighboring direction-1 link already present and the two complete transverse planes.
* These are all edges with both endpoints on the surface. Outgoing links extending past a positive outer face go to distinct leaves. Any remaining interior endpoint has an incoming edge for each coordinate equal to 1, from the corresponding lower face. Attach one as a tree link. Each other incoming link forms a square with that first one and two surface links, based at the endpoint decreased by both coordinate units.

Thus the number of fresh squares equals the number of edges in excess of a tree. No chord or face in this construction winds around a periodic direction.

Let \(dX\) denote product probability Haar. Given \(H_1\), the X tree has independent Haar links since its vertex gauges leave \(H_1\) fixed. This follows by averaging over those gauges, stripping tree leaves successively. After the tree, reveal the r chords. Even conditioned on all other links the one-link density is proportional to \(\exp(b\cdot U)\) in quaternion coordinates with \(|b|\le6\beta\). The Haar ball of radius \((6\beta)^{-1/2}\) about the maximizer has mass at least \((6\beta)^{-3/2}/16\) and exponent loss at most \(1/2\). Conditional mixtures preserve the resulting upper cap. Hence
\[
 E\,D_{\rm KL}(P_{X\mid H_1}\Vert dX)
       \le r\log\big[16e^{1/2}(6\beta)^{3/2}\big].
\]
In the other direction test the unconditional relative entropy with minus \(\beta\) times the sum of prices of the r squares just constructed. Their independence under **reference Haar** gives exponential integral \(J(\beta)^r\), \(J(\beta)\le4\beta^{-3/2}\) by SEED1 §2. SEED4 (6) and Jensen give \(E\beta P_f\le2\log512<13\) in the actual law. Therefore
\[
 D_{\rm KL}(P_X\Vert dX)\ge r[(3/2)\log\beta-\log4-13].
\]
Subtracting proves (12) since \(13.5+\log64+(3/2)\log6<21\).

In \(V_1\) charge squared distance to \(a=\nabla\log p\) instead of the optimal tilted mean, then undo the tilt. By (4) and SEED5 (4), \(w_{49}\le(401/400)(16/27)\). At each fixed pair of skins,
\[
 \int_{u_0}^U E\|A_1-a\|^2\,du
 =2[I(Z_{u_0};H_1)-I(Z_U;H_1)]\le2I(X;H_1).
\]
This follows by the same heat calculation as for H in §3 with \(f(t)=t\log t\) and likelihood relative to \(H_1\). The score identity holds for these pins by SEED4 (5). Thus \(V_1\le(401/400)(32/27)21 r_*<26 r_*\).

For a concrete sufficient estimate, let \(0\le d_k\le1\) be proved lower fractions in \(V_k-V_{k+1}\ge d_k V_k\) **after the displayed averaging**. A zero \(V_k\) ends the test successfully. Otherwise it suffices that
\[
 \sum_{k=1}^{m-1} -\log(1-d_k)
               \ \ge\ \log\!\frac{26 r_*}{11\cdot10^{-6}} .       \tag{13}
\]
Use the multiplicative recursion and (7). A fraction one gives zero thereafter. Since \(r_*\le108s^3\), the requested cumulative loss is at most \(3\log s\) plus an explicit constant. The starting estimate is uniform in \(\beta\). It still grows with the number of links. A fixed gain at a bounded number of steps does not pay this price.

### 7. Controls on the subtraction itself

Two positive heat models show why a fixed percentage rebate cannot be assumed. These are probability controls, with no Wilson dynamics.

First let X and Y be single group variables with joint Haar density \(1+\alpha\operatorname{ReTr}(XY^{-1})/2\), \(0<\alpha<1\). After heating X the same formula holds with \(\alpha e^{-3u/2}\). The likelihood has z-independent distribution over Y by Haar invariance. Every scalar gradient in §1 vanishes and the subtraction is zero, although the binary cost is positive. This control has no independent endpoint gauges.

For the opposite extreme one can even use independent gauge symmetries at the two skins. Use n vertex-disjoint squares on the inner skin with product Haar reference on all links, and a rare outer label of probability \(\rho\). Given the common label, the inner density is one. Given the rare one, it is a product of time-v group heat kernels on the n square holonomies. These are normalized under Haar. At link heat time u the rare density becomes \(g_u=\prod_{j=1}^n K_{v+4u}(U_j)\) by convolution along each square. Write \(p=1-\rho+\rho g_u\) for the inner marginal. Fix \(v>0\) small and use \(v\le u\le2v\). Put
\[
 A=K_{5v}(1),\quad B_1=K_{10v}(1),\quad B_2=K_{18v}(1),\quad
 C=\int\sqrt{K_{9v}},\qquad \rho=A^{-n}/n .
\]
Here 1 in K is the group identity. Choose v so \(AC<B_1\). Indeed the character series
\(K_t(1)=\sum_{j\ge1}j^2 e^{-(j^2-1)t/2}\)
is comparable to \(t^{-3/2}\) near zero by taking \(j\le1/\sqrt t\) for the lower bound and grouping in intervals of length \(1/\sqrt t\) for the upper bound. Also \(C\to0\) by Cauchy–Schwarz inside and outside an arbitrarily small ball, since the heat mass concentrates there. The fundamental expectation \(e^{-3t/2}\) already gives that concentration. Thus A divided by \(B_1\) stays bounded.

On this fixed interval \(p\le1+1/n\) since \(K_t\le K_t(1)\). The conditional binary loss at each z is at most \(\rho(1+g_u)/p=O(1/n)\). Yet for the diagonal of SEED5 (2) at the full marginal score a, its common/common term alone gives
\[
 \int_v^{2v} D_a\,du\ \ge\
  \frac{(1-\rho)^2\rho^2}{2(1+1/n)^2}(B_1^n-B_2^n).
\]
Indeed \(k(t,t)=t/4\) with common \(t=1/p\), and
\(-\partial_u\int g_u^2=\int|\nabla g_u|^2\).
For the exact cost,
\[
 G_u=2\rho(1-\rho)\left(1-\int\frac{2g_u}{1+g_u}\right),\qquad
 G_v-G_{2v}\le 2\rho C^n .
\]
The ratio of integrated exact cost to integrated diagonal is therefore \(O(n(AC/B_1)^n)\to0\), since \(B_2<B_1\). Almost all of the diagonal can cancel even when the local binary loss is uniformly small. For a continuous outer variable take the label to be a threshold of an independent outer square trace under its Haar marginal. Smooth the indicator into \([0,1]\) and use it as the mixture fraction in the conditional inner density. For each fixed n the original densities have a strictly positive minimum and bounded derivatives in the inner variables. Taking the transition band sufficiently small preserves the ratio limit by dominated convergence and the \(O(1/n)\) estimate by uniform boundedness at that fixed n. The independent site gauge symmetries persist.

## Not done / not checked

**GAP:** No bound of the required size on (8) or (13) for the running Wilson field. Equation (8) still needs genuine conditional starts and either the true likelihoods or a paid replacement such as (9). The 49 nodes discretize only a scalar Laplace parameter. They do not limit the tensor rank, the number of links or the cost of sampling. The original force contrast, the other seven masks and the physical seed remain open.

For SEED2 use the issued coupling at each cutoff and returned volume, \(s=\lceil L/a_{\rm mesh}\rceil\) at fixed physical L and \(s=LM\) exactly in the integer-length invocation. Require success on the same indices with the other costs, for instance eventual inner success at frequently returned outer indices. The native matching, reconstruction, parity and divergence hypotheses there remain necessary for its stated implication. Nothing here exchanges those limits or proves a continuum gap.

## Resume here

Try to bound a sum of the annular decrements in (10) using test vectors in (11) that predict the **change** of force. Directly charging a local fit to the whole force reintroduces the SEED5 obstruction. A second possibility is to replace the likelihood evaluation in (8) by a conditional comparison whose error is integrated against the same force difference.
