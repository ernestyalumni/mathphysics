# YM-SEED71qvd. Normalizing the overlap of odd rotations at a radial separator

## Result

Use the same deterministic radius r of SEED71qvc, with \(X=X_r,\ p=p_r,\ \mu=\mu_r,\ m=m_r,\ \Delta=\Delta_r\), so \(E m_f^2\le E m^2,\ \Delta\le C/s\). Write \(\nu=p\mu\). Use one interval of h consecutive j steps in \([0,s]\), **all** selected on each of the M rails. Take h odd and \(h\ge3\). For \(q_i=\pm1\) write \(y=\Gamma_{-q}x\) for the transverse action with the original raw rails fixed. Set
\[
    a=h/(1+6\beta),\qquad
    b_h=\frac{2 e^{-a/2}}{1-e^{-2a}-2e^{-3a/2}},
           \qquad \eta=2M b_h ,
\]
using \(a\ge 4,\ \eta<1\).

There are explicit nonnegative weights \(w_q(x)\) from the true hidden conditional integrals with
\[
 \begin{split}
      \sum_q w_q(x)&\le1,\qquad Z=\int\sum_q w_q\,d\nu\ge1-\eta,\\
         p(x)w_q(x)&=p(y)w_{-q}(y).
 \end{split}                                                       \tag{1}
\]
In particular the following is a **probability law** on the labeled edges, symmetric under reversing the edge and negating q,
\[
    d\mathcal E(x,q)
      =Z^{-1}\sqrt{p(x)p(y)}\sqrt{w_q(x)w_{-q}(y)}\,d\mu(x)
      =Z^{-1}w_q(x)\,d\nu(x).                                    \tag{2}
\]
The measure on q in (2) is counting measure. On precisely this overlap we obtain
\[
 \boxed{\begin{split}
   E_{\mathcal E}|m(x)+m(y)|^2 &\le 4\Delta/Z,\\
   |E_{\mathcal E}m(x)^2-E_\nu m^2|&\le1-Z,\\
   |E_{\mathcal E}m(x)m(y)+E_\nu m^2|&\le1-Z+2\Delta/Z .
 \end{split}}                                                       \tag{3}
\]

Take the least odd \(h\ge 16(1+6\beta)\log s\). On the logarithmically running family this fits and \(1-Z=O(s^{-6})\). The mismatch is \(O(1/s)\), even after normalization over rotations that move **every** rail. The remaining square in (3) has the original mass to within \(O(s^{-6})\). Thus this averaging preserves a possible coherent negative pairing. Section 4 states the additional estimate that would be needed.

## Labels

**Conjectured** pending independent review. **Source-claims** for the deterministic radius, uniform parity estimate and gauge covariance. The PI also identified the need for covariance of the tagged transition under the restoring gauges. Paper only.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in SEED71qs-axial-ramps SEED71qva-simultaneous-bands SEED71qvb-parity-spectrum SEED71qvc-radial-response
do
    git show 39ba296ce:"$N/YM-$f.md" | grep -n '^#'
done
~~~

### 1. Adjacent matching in one conditional circle

Use the discrete \(z_i\in\mathbb Z/(2h)\) of SEED71qs §1, at fixed axes, phase differences, first phase residue, and all links outside this line. The true one-rail probabilities have form
\[
         p_j\propto\exp(\rho\cos(\phi+\pi j/h)),
                  \quad 0\le\rho\le6\beta h,\qquad
                 \Big|\sum_j(-1)^j p_j\Big|\le b_h.                \tag{4}
\]
The proof is the same as SEED71qs §§1,3 and does not depend on the radial position. There are h equal phase shifts and each face contains at most one step of this rail.

Make a symmetric array \(F_{ij}\) of nonnegative masses supported on cyclic nearest neighbors, with row sums at most \(p_i\). The masses can be chosen to have total at least \(1-b_h\). To see this, choose a peak, split the cycle at the peak and the antipodal minimum, and assign the minimum to just one arm. Both arm lists are now nondecreasing from the tails toward the peak. Do not include the peak in either list.
 Starting at each tail, match its remaining mass to the next site until reaching the neighbor of the peak. This never asks for too much at a nonpeak site by monotonicity. Match the remaining demands from the two neighbors against the peak as far as possible. Only the peak or only its neighbors can now have unmatched mass. Every matched edge consumed equal masses of opposite parity, so the unmatched mass is exactly the absolute imbalance in (4). Each edge places its matched amount in both symmetric array entries.

Use uniform tie choices of peak and average over the two directions for assigning the minimum and prioritizing the final demands. Equivalently average any measurable construction over the cyclic translations of indices, pulling the answer back each time. The resulting array is equivariant under every cyclic relabeling. From state i use the subprobability transition \(F_{ij}/p_i\). It is reversible, moves by \(+1\) or \(-1\) on success, and loses at most \(b_h\) averaged over its conditional starting distribution. No uniform lower bound at an individual state i is used.

### 2. The two sweeps and the restoring gauge

Write \(\mathbb P\) for the full Wilson law. Denote by \(T_q\) the transformation of the full field adding \(\pi q_i/h\) to the selected phases of each rail, with all other raw links fixed. Here T uses **integer shift units**, even for vectors of mixed parity. It acts on X as well.

Color the rails by parity of their three transverse coordinates. At fixed opposite color and all remaining data, the conditional weight factors over the active color as no plaquette touches two moving links of that color. Apply the product of the matched transitions there. The resulting kernel is self-adjoint on \(L^2(\mathbb P)\), with row mass at most one and total loss at most the number of active rails times \(b_h\), by the conditional product and (4). Applied to any sublaw dominated by \(\mathbb P\) it gives another such sublaw. Do both colors once, averaging the two possible sweep orders so the complete kernel is again self-adjoint. Its mass under \(\mathbb P\) is at least \(1-M b_h\).

Let \(K_q(U)\) be the mass of a successful sweep with displacement q at full field U. The other endpoint is \(U'=T_qU\). Each component moved exactly once, and q is unique for these two endpoints since \(h\ge3\). Hence the joint sublaw of \((U,U',q)\) is symmetric under \((U',U,-q)\). Equivalently the two endpoints have the same marginal dominated by \(\mathbb P\). Its total mass is Z.

For any common-parity vector c let \(G_c\) now denote the **full site gauge** of SEED71qs (4) with the prescribed axes. This is distinct from T and from the transverse operation \(\Gamma_c\). It preserves \(\mathbb P\). It fixes the axes and commutes with every T because their moving phase coordinates add, with the off-rail action depending only on axes and c. At the transformed conditioning the active conditional masses are cyclic translates of their previous values. Indeed all action weights for all candidates are preserved under the same gauge, with data off the active color carried to the correspondingly transformed conditioning. Therefore each tagged transition probability remains the same by equivariance of F in §1. This holds also after the first color step, so
\[
                 K_q(G_c U)=K_q(U)
                   \quad\text{for every fixed }q,c.               \tag{5}
\]
It follows that at **each tag** the sublaw of \((U,U')\) is invariant under simultaneous application of \(G_c\). In particular \(G_{-q}\) may be applied using the actual displacement tag inside that sublaw.

Define
\[
        w_q(x)=E_{\mathbb P}[K_q(U)\mid X=x],\qquad
        y=X(G_{-q}U')=\Gamma_{-q}x .                              \tag{6}
\]
The site gauge undoes the phase changes of the rails while rotating the transverse readings. Under simultaneous \(G_{-q}\) and endpoint reversal, the new starting reading is y, the tag is \(-q\), and the resulting restored endpoint reading is x. Indeed \(G_qG_{-q}\) is identity and the same axes are used. By (5) and the averaged sweep symmetry, the sublaw on \((x,y,q)\) is therefore symmetric with negated tag. Since \(\Gamma_q\) preserves \(\mu\), this proves (1) and (2). In particular endpoint domination does not follow just from invariance for an arbitrary fixed gauge.

### 3. The weighted signed calculation

Use the unmodified reverse posterior \(m_{r-1}\) of SEED71qvc. The two **phase** endpoints \(U,U'\) agree on all its inputs. Every q in the sweep has common odd parity, so by SEED71qvb (3),
\[
    m(y)=-m(X(U')) .
\]
All these identities hold on the successful sublaw by endpoint domination and the finite tag set. Hence the first line of (3) follows from
\[
 \begin{split}
 Z E_{\mathcal E}|m(x)+m(y)|^2
 &\le 2 \int |m(X(U))-m_{r-1}(U)|^2\,d\mathbb P(U)\\
 &\qquad+2\int |m(X(U'))-m_{r-1}(U')|^2\,d\mathbb P(U')\\
 &=4\Delta .
 \end{split}                                                       \tag{7}
\]
The normalized first marginal of \(\mathcal E\) has total variation distance at most \(1-Z\) from \(\nu\), since it is obtained by normalizing a submeasure of \(\nu\) of mass Z. Apply this to \(0\le m^2\le1\). The last line of (3) follows by expanding the square in (7) with equal endpoint marginals.

These estimates also hold after drawing the initial axes independently from any fixed law before each experiment, independent of the Wilson field. One may normalize each axis choice separately, or average the unnormalized measures first and use their mean Z. Equation (7) in the second case is integrated before division by Z.

### 4. A remaining signed inequality

For any chosen normalized overlap of this type, it suffices to prove
\[
    E_{\mathcal E} |m(x)+m(y)|^2
                  \ge \gamma\,E_{\mathcal E}m(x)^2-\epsilon,
       \qquad s\gamma\longrightarrow\infty,\quad
                         \epsilon/\gamma\longrightarrow0 .         \tag{8}
\]
Indeed (3) then bounds the terminal square by \((4\Delta/Z+\epsilon)/\gamma+1-Z\). Use also \(Z\to1\) as in the stated physical range.

Algebraically, h repetitions of the all-ones transverse move give the site sign \((-1)^t\) on every rail vertex at step t in the open interval. On rungs between rails this cancels. The exact layer also has transverse leads ending off the rail set. At those free endpoints at the same internal level there is no observed longitudinal incidence, and no chart or P incidence. Applying the same site sign at each such endpoint restores the lead values as well. Thus this closes an odd walk **modulo free site gauges** for the true prediction. Equivalently one can extend the rotations to those free endpoints with a fixed axis and the ramp of the first rail. This would make the h-th power identity there too. Neither algebraic closure nor a possible choice of signs of the moves supplies the probability comparison in (8).

## Not done / not checked

**GAP:** The unproved part is (8) or a direct estimate on the negative pairing in (3). The mixed density contribution has been retained with its true weights. This argument gives no small upper on that square. A comparison for arbitrary functions could fail even if the estimate for the Wilson predictor holds. There is no continuum claim.

## Resume here

Test (8) against the true gauge covariance and with independent random initial axes. Check for functions nearly changing sign at every permitted move before assuming a uniform inequality.
