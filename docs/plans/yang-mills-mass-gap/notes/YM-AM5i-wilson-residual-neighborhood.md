# YM-AM5i. Stability of whole-line mixing in an exponentially local neighborhood of small Wilson actions

## Proposed result

Let a fine gauge-invariant action consist of an ordinary Wilson action with $0\le\beta_W\le1/25000$ and a continuous gauge-invariant vertex-box residual $\Psi$ with sufficiently small exponential interaction norm. There exist fixed $\gamma>0$ and $p_*>0$ such that all such fine inputs with $\|\Psi\|_\gamma\le p_*$ have the hereditary chart comparison and one-step split. The constants are uniform in $\beta_W$, the coarse field, volume, and the pinning class of YM-AM5g.

This extends the whole-line proof of YM-AM5h beyond its strict nearest-neighbor conditional line form. The main point is that the weighted **whole-line response to a local Wilson change** is uniformly continuous under sufficiently small exponentially summable residual interactions. An interval comparison within each line treats the residual, while a finite-window approximation preserves the favorable whole-line response bound of the unperturbed Wilson case.

For the same inputs the relative coarse action can be represented by exponentially summable box interactions as in AM5b–AM5c, with suitable adjusted exponents. The invariance of this larger Wilson-plus-residual neighborhood under repeated blocking remains open.

## Labels

- **conjectured**: the conditional-line stability, whole-line comparison and downstream neighborhood claims, pending independent source review of this note and YM-AM5g–AM5h.
- **source-claims**: projected chart, global inverse, local Wilson support and prior algebra as in those notes.
- This is a paper argument. No measurement, model call or formal verification was used.

## Evidence

### 1. Input interaction norm and conditional line comparison

Keep the Wilson part as the base action. For the residual use precisely the norm of AM5b, with unwrapped projected boxes in a periodization. Write
$$
 p=\|\Psi\|_\gamma,\quad h=100,\quad
 \gamma=\frac{\log(4/3)}{2(h+8)},\quad
 \lambda=3\gamma/2,\quad \eta=7\gamma/4,\quad \lambda_a=15\gamma/8 .
 \tag{1}
$$
Thus $\gamma<\lambda<\eta<\lambda_a<2\gamma$ and $\lambda<1/64$. After evaluating the fine terms in the gauge-fixed chart, the residual has the weighted chart bound
$$
 p_a=\sup_y\sum_{Q':y\in Q'} e^{\lambda_a D(Q')}\operatorname{osc}\psi_Q
       \le16e^{\lambda_a}p
 \tag{2}
$$
by AM5b (3). This remains uniform with arbitrary additional coarsely pinned or fully pinned cells.

Fix all other directional lines and consider the conditional law of one line. Without $\Psi$, it has the pair form and endpoint coupling of AM5h. For all allowed $\beta_W$ an endpoint's expected whole-cell Hamming discrepancy is bounded by $2/(9/100)+1<24$. Any conditional residual term has support on line cells in an interval of unwrapped length at most $D(Q')+1$. Its oscillation bound is unchanged when fixing exterior lines.

Within this line use all translated intervals of length $h$ as update blocks, truncated to unfrozen cells. The fitting torus length is at least $2h+16$. Every free cell occurs in $h$ such intervals and exactly two intervals outside it are adjacent in its direction. The weighted base column ratio at exponent $\eta$ is at most
$$
 (48/h)e^{\eta(h+2)}<2/3 .
$$
Here the bound follows directly from the endpoint coupling with arbitrary prescribed coarse coordinates and whole cells, and the exponents in (1).

For interval blocks within base distance one of a discrepant exterior cell $j$, compare the perturbed block kernel with its base Wilson kernel at the same exterior data. The residual oscillation in that conditional specification is at most $h p_a$. If $h p_a\le1/2$, the additional Hamming response between two such comparisons is at most $4h^2p_a$. There are at most $h+2$ such translated intervals, and their exponential weight is at most $e^{\eta(h+2)}$. The normalized extra column ratio is therefore bounded by $4h(h+2)e^{\eta(h+2)}p_a$.

For more distant interval blocks, their base Wilson conditional kernels agree when changing only $j$. The only residual factors contributing to the response contain $j$ and meet the interval. The argument of AM5b Section 2 bounds the Hamming response by $4h$ times their sum of oscillations for $p_a$ small. A factor of unwrapped projected diameter $D$ containing $j$ can meet at most $h+D+1$ interval origins on the line, and their weight is at most $e^{\eta(h+D)}$. Normalizing by $h$ and summing via (2) gives the additional bound
$$
 4e^{\eta h}\sup_{D\ge0}[(h+D+1)e^{-(\lambda_a-\eta)D}]\,p_a .
$$
These constants are finite and uniform over the base Wilson interval. Decrease the allowed $p_a$ so that the total weighted column ratio within a conditional line is at most $3/4$.

The weighted source bound for changing one prescribed full cell or one prescribed coarse coordinate in that line follows from the same interval count. For intervals containing the changed parameter or adjacent to it, use the diameter $h$ as response bound and the weight $e^{\eta(h+2)}$. Far intervals use the preceding direct residual-factor bound. Hence there is a finite source constant, uniform over exterior line configurations and all permitted pinning patterns. The minimal-coupling replacement argument, with each free cell in $h$ intervals, proves the following **inside-line comparison**. For any positive weights $w_i$ on its positions satisfying
$$
 w_i/w_j\le e^{\eta d(i,j)}
$$
there is a coupling of its conditional laws with a single differing fixed parameter at $s$ whose expected weighted discrepancy among free cells is at most $K w_s$, with $K<\infty$ fixed. Multiple changed parameters are handled by telescoping and the triangle inequality. This holds for arbitrary further fixed whole cells. It follows equally for the weights used on a line even when its exterior is another line rather than a full coarse field.

The smallest allowed neighborhood in the later arguments will use this uniform $K$. Only the finite-interval column and source constants just displayed enter $K$.

### 2. Stability of a localized Wilson change on a conditional line

Consider changing an exterior cell $j$ outside the updated line. First change the line's conditional Wilson factors as required by the new exterior, keeping all its residual factors fixed at their former restriction. Only a segment $I$ of at most three positions of the line can enter the difference, as in AM5h Section 3. The line's transverse coordinates are within one of those of $j$ whenever such a Wilson change is nonempty.

Let $\mu^0,\mu^1$ be these two perturbed line laws, and $\nu^0,\nu^1$ their Wilson base laws with residual removed. The base coupling from AM5h is particularly useful quantitatively. If $\delta$ is the TV bound $D^{W}_{\mathcal L,j}/2$ for the local Wilson-change segment marginal, that coupling has weighted cost at exponent $\lambda$ at most $58\delta$. It also has a cellwise discrepancy bound
$$
 b_k\le 4(91/100)^{\max(0,r_k-3)},
 \tag{3}
$$
where $r_k$ is the torus distance in the line coordinate from the center coordinate of $j$. To see this, couple $I$ maximally and propagate mismatch from its endpoints by the one-dimensional reveals of AM5h Section 2. The two endpoint contributions after telescoping are bounded by geometric tails from both ends of $I$, including the one-position shift of the private variables on a reversed reveal. Replacing the mismatch probability $\delta$ by one gives (3), valid also inside $I$. One can use the same coupling for the weighted cost and the cellwise bounds because the endpoint reveals furnish both. Common pinned cells can only remove some affected intervals.

For an integer $R\ge3$, let $B$ include all positions of the line at torus coordinate distance at most $R$ from $j$; let $B'$ use radius $R'>R+2$. Either can cover the entire line if its radius is sufficiently large. The marginal of each $\mu^a$ on $B$ is uniformly close in TV to that of $\nu^a$:
$$
 \operatorname{TV}(\mu^a_B,\nu^a_B)
 \le \epsilon=\frac14(2R'+1)p_a
             +4(2R+1)(91/100)^{R'-R-2}.
 \tag{4}
$$
Indeed condition the residual law on the exterior of $B'$ and delete all residual terms depending on the free variables of $B'$. Their total oscillation is at most $(2R'+1)p_a$ even if the box wraps and some cells are fixed. Interpolation of the log tilt, using the covariance estimate for indicators from AM5h, bounds the TV change by one quarter of this oscillation. The shortened kernel is the base conditional law given the same exterior. Compare arbitrary base exteriors by coupling their possible line interval endpoint effects. For target $B$ their mismatch probability is bounded by the second term in (4), by summing the geometric tails over $B$. If $B'$ covers the line there is no exterior cost. Averaging over the exterior laws proves (4) throughout the allowed torus sizes.

Restrict the base source coupling to $B$. Glue it to maximal couplings of each base marginal to its perturbed marginal from (4). This yields a coupling of $\mu^0_B,\mu^1_B$ with weighted cost at most
$$
 58\delta+2\epsilon\sum_{k\in B} e^{\lambda d(k,j)}
 \tag{5}
$$
and cellwise disagreement probability at most $b_k+2\epsilon$.

Given the free variables of $B$ and all originally fixed cells there, the conditional specifications on its complement $T$ under the two perturbed laws are the same apart from the pinned values of $B$. This holds because the only Wilson-factor differences are within $I\subset B$ and the residual restrictions were held the same. Use the inside-line comparison of Section 1 for the possibly differing $B$ values. Choose the weights on the full line
$$
 w_k=\exp\{\lambda d(k,j)-(\eta-\lambda)d(k,T)\}.
$$
Their ratio is bounded by $e^{\eta d(k,l)}$ by the distance triangle inequality. On $T$ the weight equals $e^{\lambda d(k,j)}$. The expected weighted cost for the complement can therefore be bounded by
$$
 K\sum_{k\in B}(b_k+2\epsilon)
        e^{\lambda d(k,j)}e^{-(\eta-\lambda)d(k,T)}.
 \tag{6}
$$
If the complement has no free cells, this cost is zero. Otherwise for $r_k\le R$ use $d(k,T)\ge R+1-r_k$. Because the affected line is transversely within one of $j$, $d(k,j)\le\max(1,r_k)$; at most two positions have a given coordinate distance. The term in (6) with $b_k$ is at most a constant times $e^{-(\eta-\lambda)R}$, by summing $e^{\eta r}(91/100)^r$ using (3). The term with $\epsilon$ in (6) and the additional term in (5) are at most $2\epsilon(1+K)(2R+1)e^{\lambda R}$. All constants are independent of the line length, pinning, Wilson input and exterior values.

Given any desired tolerance $\zeta>0$, first choose $R$ so the geometric tail bound from (6) is at most $\zeta/2$. Then choose $R'$ sufficiently larger that the second term of (4), times the preceding coefficient of $\epsilon$, is at most $\zeta/4$. Finally shrink $p_a$ to make the first term of (4) contribute at most $\zeta/4$. This proves a uniform weighted response bound for the localized Wilson change, in the presence of the fixed residual,
$$
 C^W_\lambda(\mathcal L,j)\le 58 D^W_{\mathcal L,j}/2+\zeta.
 \tag{7}
$$
Only lines actually affected by a Wilson factor need this additional tolerance term. A direct TV comparison of the two entire perturbed lines would have a length-dependent error; the finite-window and conditioned-tail comparison avoids that issue.

### 3. Changes in residual restrictions and the full column estimate

Next hold the new base Wilson line law fixed and change just the residual restrictions from the old exterior configuration to the new one. Telescope over the affected residual factors. For any one such factor, the potential difference depends only on the free line-cell subset $S$ of its support, and has oscillation at most twice the original factor oscillation. Couple the two $S$ marginals maximally; their TV is at most half that oscillation by the indicator covariance tilt argument. Given $S$, the remaining line laws agree except for differing fixed values in $S$. Apply the inside-line comparison with weights $w_k=e^{\lambda d(k,j)}$. Allowing the discrepancies in $S$ themselves, the resulting weighted cost is at most
$$
 \frac{1+K}{2}\operatorname{osc}\psi_Q
           \sum_{k\in S} e^{\lambda d(k,j)}.
 \tag{8}
$$
All intermediate conditional line interactions preserve the small bound (2) because freezing or selecting one of two restrictions of any individual term does not increase its original oscillation. Finite telescoping limits extend to absolutely summable periodized interactions by uniform bounds on the remaining potentials.

For one exterior cell $j$, a residual factor involving it has projected box containing its base and diameter $D$. Its line-cell contributions summed over updated lines use at most $4(D+1)^4$ cells, each at distance at most $D$ from $j$. Thus the weighted column contribution of all residual changes is at most
$$
 C_{\rm res}p_a,qquad
 C_{\rm res}=2(1+K)\sup_{D\ge0}[(D+1)^4 e^{-(\lambda_a-\lambda)D}]<\infty .
 \tag{9}
$$
For the Wilson changes there are at most $4\cdot3^3=108$ other directional lines affected by a fixed exterior cell, since Wilson chart supports have base diameter at most one. Use (7), the Wilson column count of AM5h, and (1) of that note. Their sum is at most $17748/25000+108\zeta$. Choose $\zeta=1/10000$ in Section 2, and shrink $p_a$ further to have $C_{\rm res}p_a\le1/100$. The full column ratio for whole-line resampling is then
$$
 \boxed{\alpha_\lambda\le17748/25000+108/10000+1/100<3/4.}
 \tag{10}
$$
The neighborhood is nonempty: every choice to obtain (10) imposes a positive, volume-independent upper bound on $p_a$, and (2) transfers it to the fine residual norm.

For a prescribed coarse parameter or prescribed whole cell $j$, the changed parameter's own line can be paid by the inside-line source comparison of Section 1 with weights $e^{\lambda d(k,j)}$. The other-line bounds are as in (10). This gives a finite uniform weighted source injection, including cases where the changed coarse coordinate is pinned and the others in that cell are free. Since each free cell belongs to exactly one line update block, the same minimal-coupling sum as AM5h Section 4 proves hereditary exponential comparison at exponent $\lambda$ with a uniform constant.

### 4. Split and local action consequences

The large-cube fiber, collar and layer proofs of AM6 use this hereditary comparison and unwrapped exponential residual locality, and apply uniformly. In particular the approximate residual bound of AM6 Section 4 discards interaction terms of large diameter touching a fine cube. The base Wilson terms have diameter one and remain in the retained local specification for every collar of at least one block. The exponential residual norm supplies the needed discarded oscillation, and the new hereditary chart comparison controls the retained conditional supports exactly as there. The unequal-charge one-step split follows with uniformly bounded $C_A$ and $C_B=(N/(2n))^4(1+O(\log N/N))$.

The coarsest original-link block Poincare argument can also be used in this neighborhood with a direct Wilson-plus-residual bound. Changing one exterior original link in the ordinary Wilson specification affects at most six fine plaquettes. Each has three other links and the corresponding one-link TV change is at most $\beta_W$ per changed plaquette by the indicator tilt bound. The exponential weighted column contribution is at most $18e^{h_0}\beta_W$ for any fixed $0<h_0<\gamma$. This is far below one-half at the specified Wilson radius. Residual original-link contributions are bounded by the exponentially summable norm as in AM6 Section 6 and can be made small uniformly. Thus the original-link uniqueness and the larger-cube block Poincare proof of that section apply.

There is a corresponding local induced relative-action description. For an input $\Phi=\beta_W\Phi_W+\Psi$ in this family, the interpolation $t\Phi$ for $0\le t\le1$ is in the same comparison neighborhood, since $t\beta_W$ and the norm of $t\Psi$ only decrease. Apply AM5b's derivative, cumulative-sum and box mixed-face decomposition steps using the hereditary exponent $\lambda=3\gamma/2$ and chart tail exponent $\lambda_a=15\gamma/8$ of (1). In its mixed-insertion derivative estimate choose $\lambda'=5\gamma/4$ and interpolate with $\tau=1/10$. Then the resulting decay exponent $(1-\tau)\lambda'=9\gamma/8$ still exceeds $\gamma$. Precisely the same summation and local box decomposition give a continuous gauge-invariant induced interaction $\Theta$ with
$$
 \|\Theta-\mathcal T\Phi\|_\gamma\le C\|\Phi\|_\gamma^{11/10}.
 \tag{11}
$$
Here the chart comparison is supplied by (10), so the earlier tiny chart perturbation radius of AM5b's whole-cube estimate is unnecessary. The insertion and covariance estimates use only a uniform norm bound on these input interactions. Such a bound exists for Wilson coefficients in (1) of AM5h and the small residual norm fixed above.

The finite-period comparison of AM5c also follows with the new exponents: its local insertion and chart ball estimates require only the uniform hereditary comparison and finite norm of the induced interaction. It gives a global log density error $C L^4e^{-\kappa L}$ between the actual finite projected law and the periodic Gibbs law of the induced $\Theta$. For the infinite description the original fine law is unique by the preceding original-link comparison. The periodized $\Theta$ measures have the same local limit as its projected fine measures by this global error, and that limit is a Gibbs measure for $\Theta$ by absolute summability and continuity of local energy differences. This conclusion requires no independent uniqueness assertion for the induced interaction at the entire enlarged radius.

The same-reference-neighborhood tower argument would now apply to any sequence of induced interactions uniformly of this Wilson-plus-small-residual form: local split and top BP hold on each reference law, and the summable periodization errors propagate via AM4–AM5c density transfer. Equation (11) alone gives no demonstration that successive induced interactions stay in this family at its outer Wilson radius. A quantitative transition estimate or a new norm adapted to the actual induced interactions is still required. In particular the present estimates are all within strong coupling and do not address physical rising coupling.

## Review targets

- Verify the conditional-line interval comparison at both pinning boundaries and its source bound for arbitrary exponential-dominated weights.
- Check the finite-window comparison (4), the coupling gluing (5), and the conditional tail weights (6), especially when the window covers most or all of a periodic line.
- Verify the factorwise residual interpolation (8) with arbitrary outside line values and frozen chart cells, and the exact count in (9).
- Review the exponent adjustment in (11), the original-link uniqueness estimate, and the finite-period interaction interpretation without an induced uniqueness assumption. The actual invariance of the larger family is left open.
