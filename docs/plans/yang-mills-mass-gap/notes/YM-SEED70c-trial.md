# YM-SEED70c. A trial law for raw Wilson boxes and the price of the rest of a slice

## Result

For the cube and exterior in SEED70b there is a probability law Q on **all** the internal links of the cube, independent of the exterior, such that
\[
    \boxed{\displaystyle
       E_Y D_{\rm KL}(P_{X\mid Y}\Vert Q)
                    \le C n^8(J^{-2}+d^{-8}) .}                    \tag{1}
\]
Here \(Y\) is the whole raw exterior or any reading of it. Q uses a truncated Gaussian, Haar variables and a deterministic mixture weight. The left side includes the ordinary marginal error \(D_{\rm KL}(P_X\Vert Q)\). When some links of X have been observed, one may use the corresponding conditional trial kernel, in the sense of §2.

This gives a finite trial in the SEED2 comparison. Equations (4)–(5) below identify the conditional information still needed for a full observation. The geometric argument in §4 shows why the allowed overlaps alone cannot finish the comparison by filling the gaps in a different order.

## Labels

**Conjectured** pending independent review. **Source-claims** for SEED2 and SEED70–70b. The PI supplied the deterministic reference construction. Paper only.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in SEED2-slab SEED70-raw-box SEED70b-growing-box
do
    git show 869397be8:"$N/YM-$f.md" | grep -n '^###'
done
~~~

### 1. Reference without a fitted marginal

Use the ordinary periodic SU(2) Wilson law with \(s\ge\lfloor\beta^{1/12}\rfloor^2\), periods \(4s,8s,8s,8s\), and \(J=\min(s,\lfloor\beta^{1/3}\rfloor)\). The vertex cube is a translate of \([0,n]^4\) with \(1\le n\le J^{1/4}\). The positive links with both ends in it form X. The full exterior reads positive links anchored at periodic maximum distance at least d from the translated lower corner, with \(C_0 n\le d\le s\). Take \(C_0\) sufficiently large as in SEED70b, in particular \(d>n+1\).

Use precisely the open-curl coordinates, positive chart and cutoff of SEED70b §§1–2,5. The chart maps injectively by H from the chord variables to an open set E, with positive probability under \(G=N(0,C)\). Use the trial
\[
 \epsilon=\exp(-\beta/n^6),\qquad
 Q_{\rm chord}=(1-\epsilon)(H^{-1})_\# G(\,\cdot\mid E)
                                   +\epsilon\,{\rm Haar}_{\rm chord}.
\]
In both branches draw the nonroot tree transports by independent Haar and invert the tree change to obtain Q. This defines a deterministic reference on X with a positive density everywhere up to choice of versions. It need not be inexpensive to sample. Its weight uses no unknown Wilson tail constant.

For the proof, keep the random flag of SEED70b on the original law, with failure probability \(b_y\) at exterior y and mean \(b\le C n^4 e^{-c\beta/n^6}\). Add the flag to the trial with failure probability \(\epsilon\), selecting its Haar branch on failure. The average divergence on the enlarged space bounds (1) from above by data processing. Nonroot tree transports cost zero by SEED70 (2). The average divergence for the flag alone is bounded by
\[
       -\log(1-\epsilon)+b\log(1/\epsilon)
                                    \le 2\epsilon+b\beta/n^6 .
\]
On success the conditional law in the chart is supported on E. Replacing the full Gaussian reference by its restriction changes the KL by \(\log G(E)\le0\). The weighted success term is therefore bounded by the Gaussian entropy in SEED70b §5 with the same unnormalized success mass. Failure against product Haar costs at most \(C\beta n^4 b+b\log(1/b)\) as there. Since \(\beta/n^6\ge\sqrt\beta\), both the flag and failure charges fit (1). Mixing over exteriors conditional on any smaller Y can only decrease the cost. This proves (1).

### 2. Past links inside and outside the cube

Suppose U and V are two readings of X and Z is a reading of the raw exterior. The joint pushforward trial of \((U,V)\) and the chain rule give
\[
 \begin{split}
 &E_Z D_{\rm KL}(P_{U\mid Z}\Vert Q_U)
   + E_{Z,U} D_{\rm KL}(P_{V\mid U,Z}\Vert Q_{V\mid U})\\
 &\hspace{38mm}\le E_Z D_{\rm KL}(P_{X\mid Z}\Vert Q)
                                      \le C n^8(J^{-2}+d^{-8}).    \tag{2}
 \end{split}
\]
All conditioning on the left is averaged with the actual law. The trial conditional is well-defined there by absolute continuity. In particular one may charge just the second term when U has already been observed. Adding arbitrary links in the intervening collar to Z is outside this argument.

For a deterministic sequence of such reveals, let W be the list of new batches \(V_j\), and let P and D denote initial readings. Suppose that at each step the **joint** history \((P,D,V_{<j})\) generates the same sigma-field as \((U_j,Z_j)\) satisfying (2) for the current box. Also require that \(U_j\) is available from \((P,V_{<j})\) alone, so the trial does not see D. Then
\[
 \begin{split}
      q_P(dw)&=\prod_j Q^j_{V_j\mid U_j}(dv_j\mid U_j),\\
      E_{P,D}D_{\rm KL}(P_{W\mid P,D}\Vert q_P)
            &\le C\sum_j n_j^8(J^{-2}+d_j^{-8})=:\mathcal B.       \tag{3}
 \end{split}
\]
Kernels on unused null histories can be completed arbitrarily. The trial is normalized by successive integration. The chain rule applies at each true prefix and uses (2) only once for its new batch. For instance, U can be empty for every box of a sufficiently separated list.

### 3. What is still needed on the full field

For any one of the eight masks of SEED2 take P equal to the actual earlier-neighbor reading and D equal to its distance-two shell. Use (3) on selected raw coordinates W of the cell, and let R be all remaining raw coordinates of the cell. Complete the trial by the true law \(P_{R\mid P,W}\). The exact local cost is
\[
 \boxed{\begin{split}
 E_{P,D}D_{\rm KL}
   (P_{W,R\mid P,D}\Vert q_P P_{R\mid P,W})
       = E_{P,D}D_{\rm KL}(P_{W\mid P,D}\Vert q_P)
                                  +I(R;D\mid P,W).
 \end{split}}                                                       \tag{4}
\]
Only the first term is paid by (3). The completion uses no D, but its evaluation can still be difficult. In particular, if for every mask the sum of the budget in (3) and the conditional information in (4) were at most \(1/20000\), the KL test of SEED2 §2 would apply. This implication does not assume independence of W and R.

There is also a direct comparison without 512 cell terms. Let A and B be complete spatial slices at times 0 and \(2s\). Use (3) with P empty, D=A, and W selected spatial links in B. Write \(B=(W,R)\). A trial on the two slices is \(P_A q P_{R\mid W}\). Using the squared transfer kernel and affinity argument in SEED2 §1 with \(t=4s\),
\[
 \boxed{\displaystyle
 K_{4s}\le 2 D_{\rm KL}(P_{A,B}\Vert P_A q P_{R\mid W})
        =2\big[E_A D_{\rm KL}(P_{W\mid A}\Vert q)+I(R;A\mid W)\big]
        \le 2\big[\mathcal B+I(R;A\mid W)\big].}                   \tag{5}
\]
Indeed the product of the two square-root trial marginals pairs with the physical transfer at power \(2s\), with each trial factor of unit second norm. Its affinity is at most \(\|T\|^{2s}/\sqrt{Z_{4s}}\le e^{-K_{4s}/4}\), using \(K_{4s}=\log(Z_{4s}^2/Z_{8s})\) on the same spatial slice. The opposite inequality on log affinity is Jensen. Thus a sum below \(1/36\) on the right inside brackets would suffice for \(K_{4s}<1/18\).

### 4. An obstruction to a direct ordering argument

Consider the following geometric use of (2) to fill a spatial slice by deterministic raw-link batches. Each newly read link lies inside the current box. Require each previously read link either to be inside this same box or to have anchor distance at least d from its root. This permits reuse of any interior subset as U and pricing its actual joint conditioning. It forbids earlier raw anchors in the unobserved collar. The boxes and d may vary at all steps.

Connect revealed anchors at periodic maximum distance at most one. After every step, each connected component of revealed anchors is contained in some single allowed box. To prove this by induction, consider an earlier component touching a new anchor, including a coincident anchor. The new anchor is within n of the current root. The touching earlier anchor is within \(n+1<d\), so it must be inside. Repeat along the earlier component. Every anchor of it must be inside the current box. All new anchors also lie inside. Components unaffected by the new batch retain their previous containment. This proves the assertion from the empty history.

A full slice has connected anchor set of periodic diameter \(4s\), whereas every allowed box has diameter at most \(J^{1/4}\). Hence no such ordering can cover the slice, even without a cost limit. This is a restriction of that specific use of the sufficient geometry. It does not rule out conditioning through a different sufficient statistic, estimating a partially disclosed boundary directly, or bounding the second term of (5) in another way.

## Not done / not checked

**GAP:** Neither conditional information on the right of (4) or (5) has been bounded at the required size. Take the actual cutoff first at each issued index and only then the prescribed outer returns. A fixed microscopic chart and an explicit trial for growing but separated boxes do not supply a physical mass gap.

## Resume here

Find a conditional estimate that tolerates earlier links in the collar. The independent root rotation used for the second-order Gaussian argument must be rechecked once the additional boundary is observed.
