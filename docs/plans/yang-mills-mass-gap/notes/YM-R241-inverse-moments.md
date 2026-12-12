# YM-R241 | Two exact spin factors and inverse moments on the exterior

## Result

Use **one fixed packing** of YM-R238. Each plaquette has exactly one selected link. Each selected link belongs to exactly one block, either a seven-link block or a singleton. Assigning the plaquette to that block partitions all faces. In particular different blocks in any list below have disjoint face sets, even if they touch a common exterior link. Choose the diagonal lower coefficient \(B_e\) using the block estimates below. On the exterior of the periodic Wilson field, for each
\[
           1\le p<p_*=\frac{14013}{1600}=8.758125
\]
one has
\[
       \sup_e\|B_e^{-1}\|_{L^p(\rho)}\le K_p,\qquad
       \sup_e\|(B_e^{-1}-A_0)_+\|_{L^p(\rho)}
                    \le K_p e^{-c_p t}.                              \tag{1}
\]
Here \(A_0=1+864\cdot436^2\). The constants \(c_p>0\) and \(K_p<\infty\) may depend on the fixed bound \(D_0\) for \((\log t)/m\). We use even periods at least eight with one side \(m\), \(t\ge100\), the untwisted fundamental \(SU(2)\) law and product unit-sphere metrics. Neither the number of blocks nor the number of exterior links appears in the constants. There are product versions of (1) for links with disjoint sets of incident blocks. In particular \(p=35/4\) is admissible.

The gain comes from retaining two potentially frustrated factors **exactly** in the central-spin potential. A two-dimensional projection of the three-sphere has connected circle fibers. This gives a polynomial cost for arbitrary linear bias and arbitrary directions of those two factors. The other four factors incur a price bounded by the minimum action of the block divided by \(p_*\) on the unfavorable exteriors. Equation (1) concerns the unconditioned exterior marginal \(\rho\). An immediate consequence is a mixed-norm entropy test, given in Section 5.

## Labels

**conjectured**. Paper argument for the conditional geometry of YM-R238. The path method uses a local Haar average, also being investigated for a uniform bound in YM-R244. We use the aligned estimate of YM-R239 and the joint plaquette moment of YM-R174. The implications from these inputs are separated below. No simulation or formal replay.

## Evidence

### 1. A two-factor comparison

Use the notation of YM-R238 (2). For each seven-link block, at fixed exterior \(z\), put \(b_i=O_i^*v_i\), \(a_i=|b_i|\le5\). After integrating the six selected spins the center \(x\) has log density up to an additive constant
\[
       F(x)=\sum_{i=1}^6 f_i(x),\quad
       f_i(x)=\log j(t|x+b_i|),\quad
       j(r)=\int_{S^3} e^{r y_1}d\sigma(y),
\]
with probability Haar \(\sigma\). For \(a_i>0\) use the affine interpolation of \(f_i\) at the two endpoints of \(x\cdot b_i/a_i\in[-1,1]\). For \(a_i=0\) use its constant value. By YM-R238 (3) and the concavity argument there, the excess over each interpolation lies in
\[
                  [0,t b(a_i)],\qquad
        b(a)=\frac{\min(1,a)^2}{2\max(1,a)}.
\]
The slope of the interpolating function of the unit coordinate has magnitude at most \(t\), since \(|(\log j)'|\le1\) and the two endpoint lengths differ by at most two. Each exact factor is also \(t\)-Lipschitz for spherical distance.

Choose any two indices to retain and call their set \(I\). Interpolate only the other four. Write \(F_0\) for this modified sum, \(P\) for a two-plane containing both retained vectors, and \(w\) for the linear slope from the four replacements. Extend the span to a two-plane if necessary. Let \(s\) be the projection onto \(P\), and write \(w=w_P+w_\perp\). The maximum of \(F_0\) on a fiber is
\[
   H(s)=\text{constant}+w_P\cdot s+|w_\perp|\sqrt{1-|s|^2}
       +\sum_{i\in I}\log j\left(t\sqrt{1+a_i^2+2b_i\cdot s}\right).
\]
This is concave on the closed unit disk in \(P\). The height of the upper hemisphere is concave, and the log partition function as a function of the squared radius is concave by YM-R190 Section 3, including at zero.

Any two endpoints \(x,x'\) admit a rectifiable path on \(S^3\) of length at most \(3\pi\) on which \(F_0\ge\min(F_0(x),F_0(x'))\) all along it. Indeed fix a unit vector \(n\) parallel to \(w_\perp\) in its positive direction, or any fixed unit vector in \(P^\perp\) when this slope vanishes. On each endpoint fiber move to \(s+\sqrt{1-|s|^2}n\) on a shortest circle arc, reversing that move at the far endpoint. The linear functional is nondecreasing on the outgoing arc. A point fiber needs no motion. Between maxima use the lifted line segment in the disk, where concavity bounds the value from below. If the projections differ, the segment lift is part of an upper semicircle in the affine two-plane through the segment parallel to its direction and \(n\), of radius at most one. This proves the length bound, including disk endpoints. No simultaneous measurable choice of paths is needed.

### 2. From paths to the joint conditional law

Here is an explicit bound for the Poincaré coefficient of \(p_0\,d\sigma\) with \(p_0\) proportional to \(e^{F_0}\). Put \(\delta=1/(1+6t)\), and let \(v_\delta\) be the probability Haar volume of a spherical ball of radius \(\delta\). Write \(f_\delta(x)\) for the average of \(f(xu)\) over \(u\) in the ball at the identity and \(\mathcal E=\int|df|^2p_0d\sigma\). Here \(F_0\) is \(6t\)-Lipschitz by the six bounds of Section 1. The unit round metric is invariant under both left and right translations. For smooth \(f\),
\[
 \|f-f_\delta\|_{L^2(p_0d\sigma)}^2
            \le \delta^2 e^{6t\delta}\mathcal E,\qquad
 |df_\delta(x)|^2\le \frac{e^{6t\delta}\mathcal E}{v_\delta p_0(x)} .
\]
For the first estimate average the squared difference along the constant speed shortest paths from the identity to each \(u\), translating \(x\) at each time. Each translation preserves Haar and changes the weight by a factor at most \(e^{6t\delta}\). For the second differentiate the average using isometric translations, apply Jensen and bound the weight on the ball from below. Use the preceding paths to bound \(|f_\delta(x)-f_\delta(x')|^2\) by \(9\pi^2 e^{6t\delta}\mathcal E/(v_\delta\min(p_0(x),p_0(x')))\). Half the integral against the two weights costs at most the same constant with the minimum removed, since the quotient of the product is the maximum and its integral against two probability Haar measures is at most two. By the triangle inequality modulo constants a coefficient for \(p_0\) is therefore
\[
       P(t)=e^{6t\delta}\left(\delta+\frac{3\pi}{\sqrt{v_\delta}}\right)^2
              =O((1+t)^3).                                         \tag{2}
\]
The last estimate follows from \(v_\delta=(2/\pi)\int_0^\delta\sin^2 r\,dr\) and \(\sin r\ge2r/\pi\) on this range.

The change in log density from \(F_0\) to \(F\) has oscillation at most \(t H_b\), where \(H_b=\sum_{i\notin I} b(a_i)\). The variance comparison of YM-R238 and its descent from the central spin to all seven links give the joint conditional coefficient
\[
       \frac13+(1+t^2/2)P(t)e^{t H_b}\le G(t)e^{tH_b},
       \qquad G(t)=\frac13+(1+t^2/2)P(t).                           \tag{3}
\]
Here \(1/3\) pays for the six independent spins given \(x\), and \(t^2/2\) results from their covariance bound \(I/4\) and the same conditional variance coefficient. The bound uses only a constant and four interpolation losses. The original uniform bound of YM-R238 remains available by taking a minimum.

### 3. Paying for the four interpolations

Use
\[
 E_*=36-\max_{x\in S^3}\sum_i|b_i+x|,\qquad h=81/20.
\]
Set \(d_i=\min(4,5-a_i)\), order these numbers nonincreasingly and retain the first two factors exactly. Ties may be resolved by a fixed index order. The bound only uses lengths and the minimum action, which are invariant. In particular \(\sum_i d_i\le E_*\), since \(|b_i+x|\le a_i+1\) at every \(x\). On \(0\le a\le5\),
\(b(a)\le1/(2(5-\min(4,5-a)))\), with equality if \(a\ge1\). Put \(r=d_3\) and \(E=E_*\). Then
\[
  H_b\le \frac25+\frac{\sum_{i=3}^6 d_i}{10(5-r)}
       \le \frac25+\frac{\min(4r,E-2r)}{10(5-r)}.                    \tag{4}
\]
Indeed \(1/(2(5-d))=1/10+d/(10(5-d))\). To bound the last fraction, the first branch increases up to \(r=E/6\). The derivative of \((E-2r)/(5-r)\) has the sign of \(E-10\). On \(0\le r\le4\) this gives
\[
 H_b\le
 \begin{cases}
       2/(5-E/6) & 0\le E\le10,\\
       E/10-2/5 & 10\le E\le24,\\
       2 & E\ge24.
 \end{cases}
\]
On \(h\le E\le10\), \(E(5-E/6)/2\) increases, starting at \(p_*\). On the last two ranges \(E\) divided by the displayed bound is at least 12. Consequently
\[
                             H_b\le E_*/p_*
                               \quad(E_*\ge h).                    \tag{5}
\]
This step is important for applying just **one** joint moment of the face prices. Squaring the large conditional coefficient in the metric estimate would lose half the moment range.

### 4. Incidence weights and joint moments

For seven-link blocks take \(C_b\) to be the minimum of YM-R238 (4), the bound in (3) here, and \(436/t\) when \(E_*\le h\), the last by YM-R239 (1). For a singleton with tilt \(tw\) in unit quaternion coordinates set \(E_*=6-|w|\), its minimum face price. Take \(C_b=1/3\) or the smaller of this and \(3/(2t|w|)\) if \(|w|>0\), by YM-R201 (1) and YM-R239 (5). Thus on all blocks
\[
 C_b\le436/t\quad(E_*\le h),\qquad
 C_b\le G(t)e^{t E_*/p_*}\quad(E_*>h).
\]
The singleton assertion on the first set uses \(6-h=39/20\). These choices do not increase the threshold of YM-R238 (9).

Recall \(W^{-1}=I+4\sum_b C_b V_b\), with \(V_b\) the covariance form of the exterior score of block \(b\). Let \(n_{be}\) count its faces containing exterior link \(e\). The disjoint face groups give \(\sum_b n_{be}=6\). By YM-R238 (5),
\[
 \begin{split}
    W^{-1}&\preceq\operatorname{diag}(B_e^{-1}),\\
    B_e^{-1}&=1+4t^2\sum_b n_{be}C_b\min(108,36 C_b)
                 \le A_0+\sum_b n_{be} R_b,\\
    R_b&=432t^2 C_b\,\mathbf1_{\{E_*>h\}} .
 \end{split}                                                        \tag{6}
\]
For every positive \(C_b\), irrespective of which branch realizes the minimum,
\[
   C_b\min(108,36C_b)\le36C_b^2,\qquad
   C_b\min(108,36C_b)\le108C_b.
\]
Use the first upper bound on the favorable blocks, including when \(436/t>3\), and the second on the others. This gives respectively \(4\cdot6\cdot36\cdot436^2\) and the **first** power of the exceptional coefficient. It is enough to use the same coarse score estimate for both sizes of block.

Fix \(p<p_*\) as in (1), \(p/p_*<\gamma<1\), \(\epsilon=\gamma-p/p_*\). For any deterministic list of \(k\) distinct blocks the sum of their minimum prices is bounded pointwise by the prices of their at most \(36k\) distinct faces. Explicitly, if \(F_b\) is the assigned face set, \(E_*(b)\le\sum_{a\in F_b}(1-\operatorname{ReTr}(U_a)/2)\), and there is no multiplicity in the sum over the union. The moment of YM-R174 (4), with \(C_{\gamma,D_0}\) taken nonnegative, applied to that union gives
\[
 \mathbb E_\rho\prod_{j=1}^k R_{b_j}^{\,p}
     \le \left[(432t^2G(t))^p
          \exp\left(36 C_{\gamma,D_0}-\epsilon t h\right)\right]^k. \tag{7}
\]
Here we used the joint event that each minimum exceeds \(h\), writing the exponential with coefficient \(p/p_*\) as the one with coefficient \(\gamma\) times \(e^{-\epsilon t\sum E_*}\). The minimum prices are functions of the exterior, so the expectation is under the original marginal, even when their exterior neighborhoods overlap. No conditional estimate of the probability of a bad block given all other exteriors is assumed.

Let \(a_p(t)=432t^2G(t)\exp((36C_{\gamma,D_0}-\epsilon t h)/p)\). This is bounded by a constant times \(e^{-c_p t}\), for example with \(c_p=\epsilon h/(2p)\). For links \(e_1,\ldots,e_k\) whose sets \(\{b:n_{be_j}>0\}\) are pairwise disjoint, expand the products of sums in (6) and use the triangle inequality in \(L^p\) and (7). This gives
\[
 \left\|\prod_{j=1}^k(B_{e_j}^{-1}-A_0)_+\right\|_p\le (6a_p(t))^k,
 \qquad
 \left\|\prod_{j=1}^k B_{e_j}^{-1}\right\|_p\le (A_0+6a_p(t))^k .    \tag{8}
\]
In particular we have (1). In the absence of separation, the same proof works if every block occurs at most \(s\) times among the incident lists and \(ps<p_*\), replacing \(a_p\) by \(a_{ps}\). Indeed for any expansion term with multiplicities \(m_b\le s\), use Hölder with \(s\) groups, placing the \(m_b\) copies of each block in different groups. Empty groups contribute one.

### 5. A weaker deterministic test

Let \(g_i\) be positive smooth invariant densities in the exterior with positive priors \(\pi_i\) and \(\sum_i\pi_i g_i=1\) pointwise. Write \(G_e=(\sum_i \pi_i |d_e\sqrt{g_i}|^2)^{1/2}\). With \(q=2p/(p+1)\), Hölder on the exterior gives
\[
  \sum_i\pi_i E_W(\sqrt{g_i})
      \ \ge\ \sum_e\int B_e G_e^2\,d\rho
      \ \ge\ \frac1{K_p}\sum_e\|G_e\|_{L^q(\rho)}^2.                 \tag{9}
\]
For the last step split \(G_e^q=(B_e G_e^2)^{q/2} B_e^{-q/2}\) and use \(q/(2-q)=p\). The same bound applies with an arbitrary finite number of labels. At \(p=35/4\) the field exponent is \(70/39\). It matters that the square sum over labels is **inside** this field norm. This \(q\) is unrelated to a contraction parameter.

Consequently the cost \(\Gamma_{\rho,W}(\theta)\) of YM-R238 is at most the supremum of
\[
             \sum_i\pi_i{\rm Ent}_\rho g_i
                      -\frac{\theta}{K_p}\sum_e\|G_e\|_q^2          \tag{10}
\]
over the same families. This removes the random coefficient at a loss in gradient integrability. For deterministic exterior tangent vectors the moment of \(\langle v,W^{-1}v\rangle\) is also controlled in \(L^p\) by \(K_p|v|^2\), by (6) and the triangle inequality, in a fixed orthonormal trivialization. These statements do not assert a bound on the \(p\)-th matrix power of \(W^{-1}\) by the \(p\)-th power of the diagonal in (6).

A full unweighted \(L^2\) comparison cannot follow from inverse moments alone. Even on a uniform circle let a scalar coefficient be \(a\) on an interval of length \(a^p\) and one elsewhere, with \(0<a<1\) and normalized circumference one. The inverse \(p\)-th moment is at most two. Put a nonzero smooth mean-zero bump \(f\), \(|f|\le1/2\), inside this interval, and take the two likelihoods \(1\pm f\) with equal priors. The weighted energy is exactly \(a\) times the unweighted one. The bump can be scaled down to meet any fixed positive bound on its log derivatives. This example concerns the inference from moments. It does not rule out extra regularity at the Wilson optimizer.

## Not done / not checked

GAP: (10) still involves the entropy of an interacting exterior law. The bounds are uniform in the box size but their constants can be large, especially near \(p_*\). Even a control for each link does not give a volume-independent essential bound on the largest inverse coefficient. No physical six-percent bound, continuum construction or mass gap follows.

## Resume here

Test the mixed gradient norm in a model with a known entropy inequality. For a Wilson application the needed bound is a sum of costs at the simultaneous distances of YM-R238 Section 5, including the shortest step. In particular a result at only one fixed mesh or for a chosen finite list of labels would leave the main issue open.
