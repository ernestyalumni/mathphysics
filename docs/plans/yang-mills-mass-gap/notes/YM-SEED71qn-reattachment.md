# YM-SEED71qn. A Wilson example where reattaching the first readings costs a full sign

## Result

Use the original one-bit Wilson experiment of SEED71f. Let \(s\ge\beta\) be large, \(1\le d\le\beta^{1/4}\) an integer,
\[
         h=d\left\lceil5(1+6\beta)(\log s)/d\right\rceil,\quad
         k=2h\le s/2,\quad n=h/d,\quad
         \mathcal C=(B,D_{\partial,k}) .
\]
Write \(U\) for the bound in SEED71qm. There are two finite readings H and Y of \(O(1+n)\) bits each such that
\[
 \begin{split}
  |E[S\mid\mathcal C,H]|,\ |E[S\mid\mathcal C,Y]|
                              &\le U(h)=O(s^{-3})\quad\text{a.s.},\\
  P\{\widehat S(\mathcal C,H,Y)\ne S\}&\le C n e^{-c\beta/d}=:\eta .
 \end{split}                                                       \tag{1}
\]
H uses only adjoints of a few of the erased tangents at multiples of d. Y is invariant under every site gauge, but includes a global closed-path test using the actual connector. In the issued physical regime \(\log s=O(\beta)\), the last error is \(o(1)\). In particular
\[
 E\big(E[S\mid\mathcal C,H,Y]-E[S\mid\mathcal C,Y]\big)^2
                      \ge 1-4\eta-U(h)^2 .                        \tag{2}
\]
The same holds when disclosing the underlying raw tangents instead of H. This rules out controlling the reattachment term in SEED71qm (6) by the two separate gains for its general invariant class with designated omissions. The example has a different support from the local forecast messages.

## Labels

**Conjectured** pending independent review. **Source-claims** for the pin and sufficient-cut geometry, single-strip concentration and rail estimate. The PI requested the explicit lift and path checks. Paper only.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in SEED60-rotation SEED71c-sign SEED71d-blanket SEED71f-restoration SEED71qm-blind-windows
do
    git show 38539f257:"$N/YM-$f.md" | grep -n '^#'
done
~~~

### 1. Top vertices and transported coordinates

Use the \((t,x=x_j)\) plane with remaining coordinates zero. Denote \(v_i=(2s,id)\), \(0\le i\le n\). Use the two remaining spatial axes a,b and at \(v_i\) take the two rooted squares with step orders \((a,b,-a,-b)\) and \((-a,-b,a,b)\). These are tangents of the top facet, strictly away from its transverse sides. The inward parallel neighbors at \(t=2s-1\) are free, so the links belong to the sufficient shell. At \(x=0\) they are supplied by the cut. Those at \(x=d,\ldots,h\) belong to the restoration list. In particular all of these raw links are retained if the open interval of erasure is just \((h,2h)\).

From each square take the axial vector of the skew part of its adjoint rotation matrix. Under a site gauge \(g\) this vector transforms by \({\rm Ad}(g_{v_i})\). The two vectors are nonzero and noncollinear almost surely. This follows under product Haar from the two private edges, and hence by absolute continuity under Wilson. Gram–Schmidt in the fixed order followed by the oriented cross product gives \(E_i\in SO(3)\) with the same covariance. Fix a measurable lift \(T_i\in SU(2)\) of \(E_i\). Under g,
\[
                        T_i\longmapsto \epsilon_i g_{v_i}T_i,
                                    \qquad \epsilon_i\in\{\pm1\}.
\]
Use invariant default readings on degeneracy. Null sets may be discarded throughout.

Define H to be fixed net labels of the \(E_i\), with operator distance at most \(1/256\). The net is independent of all lattice sizes. Lifts \(\widetilde T_i\) of their representatives satisfy
\[
                    |\widetilde T_i-\sigma_i T_i|\le 1/256
\]
for some signs \(\sigma_i\). Indeed for relative rotation angle \(0\le\theta\le\pi\), the smaller quaternion chord is \(2\sin(\theta/4)\le2\sin(\theta/2)\), the adjoint operator distance. These signs need never be found.

### 2. A gauge-invariant list that omits the first half of every rail

Let \(R_i\) be the top straight j run from \(v_{i-1}\) to \(v_i\), \(1\le i\le n\). Its raw links are in the cut. Let \(L_i\) run down one step in time from \(v_{i-1}\), across in j to x coordinate \(id\) at time \(2s-1\), and back up one time step. All its positive anchors are at time \(2s-1\) with \(0\le x\le h<s\), inside F. The two short runs are transverse and the long run is one step inside the rail plane.

Write \(p=(0,0),\ q=(0,s)\). Use the SEED71f §2 notched path
\[
 p,\ (0,-s),\ (s,-s),\ (s,-s-1),\ (2s,-s-1),\
 (2s,2s),\ (s-1,2s),\ (s-1,2s-1),\ (0,2s-1),\ q .
\]
Let A be its initial portion from p to \(v_0\) and D' its terminal portion from \(v_n\) to q, with the same notation for transports. These use only P and retained sufficient-shell links. In particular the top j steps of A end at x zero, with anchors \(-s-1,\ldots,-1\). Those of D' begin at x h and have anchors \(h,\ldots,2s-1\). The two exterior columns and transitions lie outside the open cut. Define the return transport from \(v_n\) to \(v_0\) by
\[
             J=D'K^{-1}A=S J_0,\qquad J_0=D'\kappa([K])^{-1}A .
\]
Here \(K=S\kappa([K])\) is the actual Q connector along time zero. It uses no shell rail. Thus J uses **no** rail step with \(0\le x<h\) and in the second half of the cut uses just the specified top line with both other spatial coordinates zero. \(J_0\) is computable at \(\mathcal C\).

For any transport from \(v_i\) to \(v_j\) set \(\overline L=T_i^{-1}LT_j\). It transforms by \(\epsilon_i\epsilon_j\) because the endpoint gauges cancel. For a quaternion u choose the first index \(a(u)\) maximizing the absolute value among its four real coordinates, and put \(b(u)=\operatorname{sign} u_{a(u)}\). The chosen magnitude is at least \(1/2\). The index is even and b is odd. Disclose as Y the \(n+1\) indices of \(\overline L_1,\ldots,\overline L_n,\overline J\) and the one bit
\[
                   \chi=b(\overline J)\prod_i b(\overline L_i).
\]
Every endpoint sign occurs twice around this closed chain, so \(\chi\) is gauge invariant. The extra return index lets us use quantized frames without needing to recover the positions of near ties.

### 3. Separate and joint sign estimates

The reading \((\mathcal C,H)\) is a function of the raw sufficient cut on \([h,2h]\) together with B. This holds even for the underlying raw tangent readings at h. Apply SEED71qm (2) on this interval with all h steps private on each rail.

For Y one can use the full interval \([0,2h]\) and take the first h steps on every rail as private. The frame inputs are transverse. The bypasses and return path meet no private edge, and the full Y preserves all internal rotations and the disconnecting center flip. Thus (2) of that note applies again. As \(54s^2 f(e^{-h/(1+6\beta)})=O(s^{-3})\), these arguments give the first line of (1). They do not require that the sign be independent of the connector used in the return path.

For the joint reading, replace each \(L_i\) by \(R_i\), J by \(J_0\), and \(T_i\) by \(\widetilde T_i\). At the disclosed indices take the signs of the resulting coordinates, using any default at zero. Multiply all those signs and \(\chi\) to estimate S. On
\[
                        |R_i-L_i|\le1/4\quad(1\le i\le n)
\]
the framed replacements are within \(1/4+2/256<1/2\) of \(\sigma_{i-1}\sigma_i\overline L_i\), and the return replacement within \(2/256\) of \(S\sigma_n\sigma_0\overline J\). Hence every coordinate sign is correct with the indicated multipliers, and again the endpoint signs cancel. Each discrepancy is the chord of an ordinary width-one rectangle of length d. SEED60 (1) and a union bound give the second line of (1), without conditioning on the recorded frames. Predicting by this sign costs at most \(4\eta\) in mean square. Conditional expectation minimizes that cost, yielding (2) by orthogonality.

## Not done / not checked

**GAP:** This is a control on the original Wilson law with an extra global disclosure. Its closed-path bit uses K itself. The comparison does not show that any local SEED71qm threshold experiment unlocks the sign. It does not estimate \(I(S;D\mid B)\) from below at physical width. No continuum conclusion follows.

## Resume here

Replace the global fundamental loop test by projective measurements and check the role of the remaining field support.
