# YM-SEED71qvm. Simultaneous radial erasures with the true inward target

## Result

Let \(g=m_{r-1}\), \(m=m_r=E[g\mid X_r]\) and \(\Delta_r=E|g-m|^2\) as in SEED71qvc, for any \(s/4\le r\le s/2\). Take a deterministic packing of \(N\asymp s^3\) active longitudinal links on a flat part of the observed radial surface as in §1. Let I be an independent uniform k-subset of this packing. For each fixed set I erase those raw links in \(X_r\) and keep all other observations. Allow **any** further reading of \(X_r\), including all rail products. Call the result \(W_I\), and define the actual residual
\[
                 R_I=E|m-E[m\mid W_I]|^2
\]
at that deterministic choice. For absolute constants independent of the coupling and \(0\le k\le N\),
\[
 \boxed{\quad
        \Delta_r+E_I R_I
              \le 2\sqrt{\Delta_r}\,\exp(C k^2/N).
       \quad}                                                       \tag{1}
\]
In particular at the minimizing radius, rejecting the individual readings on \(k=\lfloor\sqrt N\rfloor\asymp s^{3/2}\) positions at once costs \(O(s^{-1/2})\) in mean over the masks. Some deterministic choice attains that bound. There is also a deterministic choice for each radius with this cost in mean over any macroscopic radial interval. All raw target and observation laws are unchanged. The comparison uses a randomized reconstruction for an upper bound on an optimal squared risk.

## Labels

**Conjectured** pending independent review. **Source-claims** for the original radial layers, Wilson one-link tilt and normalized-face comparison. The PI checked an initial exponent-one estimate for the tilted link. Here we use an extra cube comparison to stay strictly below one. Paper only.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in R552ch-wilson-seam SEED41e-odds SEED71-actual-pins SEED71qvc-radial-response SEED71qvk-inward-contraction SEED71qvl-conditional-overlap
do
    git show 33e65aee6:"$N/YM-$f.md" | grep -n '^#'
done
~~~

### 1. One visible proposal per candidate

Take time coordinate \(-r\), active j coordinate and both remaining coordinates between \(s/4\) and \(3s/4\). Use a grid of spacing eight in the latter three coordinates, all chosen links directed along j. Thus \(N\asymp s^3\). Distinct candidate links have disjoint radius-two face neighborhoods, taking these neighborhoods to contain the incident plaquettes and the elementary cubes around each link. They are outside P and Q. In particular no face contains two candidates.

Write H for the full raw complement of the entire packing. It fixes g. At H the true laws \(p_i\) of the candidate links are independent, by the Wilson action. For a single candidate all four tangential staples of its two directions transverse to j within the facet are visible without any candidate link. The two normal staples may use hidden data. These are the six unit quaternion transports around the other three sides of the corresponding plaquettes, oriented to pair with the candidate by Euclidean dot product. Write
\[
       b=t v+H_0,\qquad 0\le t\le4,\quad |v|=1,\quad |H_0|\le2 ,
\]
where \(t v\) is the sum of the four visible staples, taking an arbitrary fixed unit v if the sum vanishes, and \(H_0\) is the sum of the other two.

Against probability Haar put
\[
    p_i(u)=\frac{e^{\beta b\cdot u}}{Z(\beta|b|)},\qquad
    Q_i(u)=\frac{e^{K\beta v\cdot u}}{Z(K\beta)},\qquad
    Z(a)=e^a J(a),\quad K=6000 ,
\]
where \(J(a)=\int e^{-a(1-\Re u)}du\). The proposal \(Q_i\) depends only on readings outside the entire packing. The normal staples enter the estimates only.

### 2. A strict local face bound

Set \(A=|b|-b\cdot v\). We first claim
\[
                  A\le6-|b|,\qquad
            A\le(6-|b|)/2\quad\text{if }t\ge1.                    \tag{2}
\]
For the second claim maximize \(3|b|-2 b\cdot v\). By convexity in t and in \(H_0\) it suffices to consider \(t=1,4\) and \(|H_0|=2\). With \(x=H_0\cdot v\in[-2,2]\), the two functions are \(3\sqrt{5+2x}-2-2x\) and \(3\sqrt{20+8x}-8-2x\). The first attains \(21/4\) at the stationary point and the second increases to 6. This proves the second bound. The first follows on this range too. For \(t\in[0,1]\) use convexity of \(2|b|-b\cdot v\) and the bound 6 at \(t=0,1\).

Let \(C_i\) be the sum of \(1-\Re U_f\) on the six incident faces and the other faces of the four elementary cubes using the candidate and two mutually perpendicular signed tangent directions in the facet. Count each face only once. In particular
\(C_i\ge6-b\cdot u_i\ge6-|b|\).

If \(t<1\), two visible staples belonging to perpendicular directions have distance at least \(1/2\). Otherwise both opposite pairs are at distance at most one by triangle and all four perpendicular pairs have distance at most \(1/2\). The squared norm of the sum would be \(16\) minus the sum of the six squared distances, hence at least 13.

The two three-edge paths for this witness pair make the boundary of the complementary four faces of their cube. Its holonomy chord is the distance of the two staples. Multiplying the four transported plaquette holonomies gives the boundary holonomy up to conjugation, by canceling internal edges along a spanning cut of the disk. Thus the distance is at most the sum of those four chords. Their prices sum to at least \(1/32\) by Cauchy, and none meets the candidate link. All four possible cubes were included before selecting the pair. In this case \(C_i\ge6-|b|+1/32\). In both cases (2) implies
\[
                           A\le(192/193) C_i .                        \tag{3}
\]

With \(z=b\cdot v\), the conditional maximum ratio is
\[
 \sup_u Q_i(u)/p_i(u)
   =\frac{J(\beta |b|)}{J(K\beta)}
                 \exp\{\beta(|b|+|Kv-b|-K)\}.
\]
The exponent coefficient equals
\[
     A+\frac{|b|^2-z^2}{|Kv-b|+K-z}
                \le(1+6/(K-6)) A .
\]
For \(|b|\ge1\) the J ratio is bounded by a constant depending only on K by SEED71 §2. For \(|b|<1\) the ratio is at most \(C_K(1+\beta)^{3/2}\), while \(A\le2\) and \(C_i\ge5\). This absorbs the polynomial. Consequently, with the fixed \(\theta=999/1000<1\),
\[
                   \sup_u Q_i(u)/p_i(u)\le C e^{\theta\beta C_i}.    \tag{4}
\]

The left side is H-measurable, and (4) holds for every original link value used on the right. Put \(B_i=\int Q_i^2/p_i\). For any deterministic subset D of candidates,
\[
                          E\prod_{i\in D} B_i\le C_*^{|D|}.          \tag{5}
\]
Indeed \(B_i\le\sup Q_i/p_i\). Integrate (4) under the full ordinary Wilson law. The face sets are deterministic and disjoint, so use SEED41e (3) with \(\beta/2\) in the exponent replaced by \(\theta\beta\). Explicitly, R552ch (1) for normalized Wilson faces at \((1-\theta)\beta\) applies since their Fourier multipliers are no larger. Undoing normalization costs \(J((1-\theta)\beta)/J(\beta)\le C_\theta\) per face. There are at most 22 faces per candidate. The constant in (5) may be very large but it is independent of k, s and \(\beta\).

### 3. Averaging the risk over the masks

Given I, reconstruct the missing links independently using \(Q_i\), leaving all other observed variables fixed. Ignore any further product data even when it is available. Evaluate the original full predictor m on this synthetic visible field, using the same B. This is an admissible randomized estimator of g at \(W_I\). It need not reproduce the observed products. The risk of the optimal estimator is \(\Delta_r+R_I\) by projection. For the comparison estimator the synthetic joint law of H and the candidate vector is obtained from the original by the density
\[
                            L_I=\prod_{i\in I} Q_i/p_i .
\]
This holds because H fixes g and the free candidate law at H is a product. The estimator itself uses no unobserved H coordinates. It evaluates the same m for all I. Therefore the averaged risk gives
\[
       \Delta_r+E_I R_I\le E[L(g-m)^2],\qquad
                              L=E_I L_I .                            \tag{6}
\]

The mask is available for the optimum on the left. On the right the error integrand after replacement has no mask argument, so the density is averaged **before** its square. With two independent masks I and J, (5) gives
\[
 E L^2=E_{I,J}E\prod_{i\in I\cap J} B_i
          \le E_{I,J} C_*^{|I\cap J|}
          \le (1+(C_*-1)k/N)^k\le e^{(C_*-1)k^2/N}.
\]
For the penultimate bound take \(C_*\ge1\), expand the product over i in I of \(1+(C_*-1){\bf1}_{i\in J}\), and use \(\Pr(D\subset J)\le(k/N)^{|D|}\). Finally \(|g-m|\le2\), so \(E(g-m)^4\le4\Delta_r\). Cauchy in (6) proves (1), without a union bound on k separate gains.

### 4. Scope for the projected residual

The same argument works for any independent choice of mask with cost \((E_{I,J} C_*^{|I\cap J|})^{1/2}\) in place of the exponential in (1). For the uniform mask at \(k\le C_0\sqrt N\), summing the estimates over a deterministic set of l eligible radii and using \(\sum_r\Delta_r\le1\) gives mean error at most \(C(C_0)/\sqrt l\) by Cauchy. One can take a deterministic mask at each radius by minimizing over the finite choices. At a minimizing radius for \(\Delta_r\), all but an \(O(s^{-\eta})\) fraction of the masks have loss at most \(s^{-1/2+\eta}\) for fixed \(\eta>0\).

For a prescribed SEED71qvk comparison retain every raw input required there and every transport. Use the estimate on a packing of positions outside the required raw list. Arbitrary additional retained readings can only decrease the optimal error. Thus for an unchanged projection P onto tests measurable in \(W_I\), the residual splits exactly as

\[
     \|(I-P)m\|_2^2=R_I+\|(I-P)E[m\mid W_I]\|_2^2.
\]
For example if the raw bank in SEED71qvk §4 is deterministic and uses \(o(s^2)\) links at each step, the present grid still contains \(\asymp s^3\) eligible links after excluding the bank. This pays the first term in mean at deficit scales \(\alpha_r\gg s^{-1/2}\) at the minimizing radius. In the linear example that scale is available for \(n=o(s^{3/2}/(1+\beta)^2)\). The second term still depends on the readings outside the bank which the masked estimate has retained.

## Not done / not checked

**GAP:** The estimate is averaged over masks and concerns the actual loss from a sparse deletion. It does not bound all choices, erase a positive fraction of the surface, or show that the inward prediction is well approximated by the bank. Iterating the estimate with the original \(\Delta_r\) at each new deletion would change the prediction problem. No continuum gap follows.

## Resume here

To extend the deletion size, keep the common risk in (6) and seek a comparison of replacement laws with lower cost per shared site, or a signed estimate exploiting the actual factor \((g-m)^2\) in that integral.
