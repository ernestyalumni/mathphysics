# YM-SEED71d. The sufficient shell and exact center flips inside it

## Result

In the one-bit masks the shell needed for the actual sign has exactly \(54s^2\) straight longitudinal lines through the cell's j interval. The estimate of SEED71c (2) applies with this smaller count after erasing \((135s^2+18s)(k-1)\) transverse links from that sufficient shell.

For the **full** sign with nothing erased, a change of variables on the hidden links flips the same \(54s^2\) crossing faces at a time. Disclosing the orbit under those changes gives an explicit upper bound. In the ordinary Wilson law this upper bound tends to its maximal value as \(\beta\to\infty\), uniformly for integer \(s\ge8\). The calculation isolates a conditional cancellation lost by that disclosure.

## Labels

**Conjectured** pending independent review. **Source-claims** for the charts, bridge estimate and simultaneous face softening. The PI supplied the exact cross-section counts and pointed out the partition factor in the one-link restoration law. For related center disintegrations see R83j. Here the auxiliary orbit has only s independent flips. Paper only.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in R83j-active-center-comparison SEED2-slab SEED41e-odds SEED71-actual-pins SEED71c-sign
do
    git show d9d0407d4:"$N/YM-$f.md" | grep -n '^#'
done
~~~

### 1. Conditional sufficiency

Keep SEED71c's torus, mask, coordinates, \(B=(P,W,[K])\) and sign S. Use N for all the links anchored in the closed radius-one cell neighborhood and \(F=N\setminus P\). Let \(D_\partial\) be the subset of the distance-two shell D sharing a plaquette with F. An edge set can also denote its reading.

The density conditional on every link off F is the product of the Wilson factors touching F, normalized by integration over F. All fixed links therein belong to P or \(D_\partial\), since plaquette anchors have cell offsets differing by at most one. Thus
\[
    F\ \perp\ D\ \mid P,D_\partial .
\]
The same independence for a target function of F persists after adding any other functions of F and P to the conditioning, by disintegrating the same conditional product. In particular
\[
 \begin{split}
 I(W,[K];D\mid P)&=I(W,[K];D_\partial\mid P),\\
 I(S;D\mid B)&=I(S;D_\partial\mid B),\qquad
 m:=E[S\mid B,D]=E[S\mid B,D_\partial].
 \end{split}                                                       \tag{1}
\]
This also holds in the second line with any additional disclosure measurable in \(F,P,D_\partial\) in both conditioning fields. It concerns the **complete** sufficient reading. After erasing part of it the rest of D might help predict what was erased.

### 2. What crosses the band

Put \(x=x_j\) and \(V=[-s,2s-1]^3\) in the three transverse coordinates including time, using the indicated lift. At \(0\le x<s\) all anchors with transverse coordinate in V are free. The possible anchors sharing a face with a positive edge at y in direction \(\mu\) are y and
\[
          y+e_\mu,\quad y+e_\nu,\quad y-e_\nu,\quad
                     y+e_\mu-e_\nu,\qquad \nu\ne\mu .
\]
The time axis has two distinct first outside levels, despite their belonging to the same opposite time cell.

* A longitudinal edge in \(D_\partial\) at such x must be just one transverse step from V. Its inward parallel neighbor is free. This gives \(M=6(3s)^2=54s^2\) lines each containing the complete run.
* For a transverse edge at \(1\le x<s\) with one outside coordinate, it must be on a first outside plane. The two directions tangent to that plane other than j each work by the inward parallel neighbor. Each has one face touching F. A positive normal works only on a low plane, where its forward step reaches V. For example use the remaining direction j in the square with transverse normal going inward, so the j edge one step inward is free. The count is \(108s^2+27s^2\).
* With two outside coordinates the only possible shift into N is \(+e_\mu-e_\nu\), with the \(\mu\) coordinate low and the \(\nu\) coordinate high. Both are transverse and each is on its first outside plane. The shifted positive \(\nu\) edge is free. This gives \(6(3s)=18s\) edges with one face touching F each. No further cases occur.

Choose any \(0\le a<a+k\le s\) and let R be the transverse edges of \(D_\partial\) at \(a<x<a+k\). Write \(D_0=D_\partial\setminus R\). Its M longitudinal runs cross the interval. Removing those runs in addition disconnects the two slabs in the observed graph with P. The internal vertices of each run see only their own line in \(D_0\), and miss P and Q. Hence the gauge reduction to the M products and the sequential Haar comparison of SEED71c §§2–3 give
\[
 \begin{split}
 |R|&=(135s^2+18s)(k-1),\\
 I(S;D\mid B)&=I(S;D_0\mid B)+I(S;R\mid B,D_0),\\
 I(S;D_0\mid B)&\le M f(e^{-2k/(1+6\beta)}),\qquad
 f(u)=(1+u)/(1-u)^3-1 .
 \end{split}                                                       \tag{2}
\]
For \(k=\lceil2(1+6\beta)\log s\rceil\le s\) the last line is \(O(s^{-2})\).

For clarity consider restoring a single link e in R after an arbitrary fixed subset of its peers. Write H for the observed history, optionally including S. None of these data uses e. At fixed other links the e density is \(\exp(b\cdot u)/Z(b)\) against Haar, with \(Z(b)=\int\exp(b\cdot u)du\). For a single mixed face \(b=b_{\rm out}+\beta v\), with \(v\) its unit staple and \(|b_{\rm out}|\le5\beta\). If \(E_0\) uses the law with the six incident factors omitted, the density at this history is
\[
        \frac{E_0[\exp(b\cdot u)\mid H]}{E_0[Z(b)\mid H]}.          \tag{3}
\]
This follows by integration before conditioning, with the constant Wilson shifts canceling. Averaging the normalized tilt in the omitted law would miss the reweighting by \(Z(b)\). Both parts of b may be hidden.

### 3. Exact full-sign formula on s hidden flips

For each \(r=0,\ldots,s-1\) let \(T_r\) negate every j link with anchor \((x,y)=(r,y),\ y\in V\). These changes preserve product Haar and move only F. They preserve D and P. On the cell graph G they act as the site sign which is negative beyond level r and positive through level r. This also holds for leads, with the j lead crossing only at \(r=s-1\). The negative contacts of SEED71 §4 are at level zero and the positive contacts at level s. The extra inactive lead contacts in that note are on level zero. Hence these transformations fix W and \([K]\) while each reverses S.

Exactly the plaquettes with one j link selected and the other outside are flipped. They are indexed by the M boundary bonds of V, at j level r. Denote this face set by \(\Gamma_r\), and put
\[
   H_r=\beta\sum_{p\in\Gamma_r}\operatorname{Re}U_p,\qquad
   L_r=e^{-2H_r}.
\]
The \(\Gamma_r\) are disjoint for distinct r. Each contains one face per longitudinal shell line at r, including the low side where the plaquette is based outside V. The density ratio under \(T_r\) is \(L_r\). Let \(\mathcal O\) be the field modulo the group generated by the s commuting involutions. Then \(A=(B,D_\partial)\) is measurable in \(\mathcal O\). At a representative, assignments \(\epsilon_r=\pm1\) keeping or flipping each slice have probabilities proportional to \(\prod_r e^{\epsilon_r H_r}\). They multiply the representative sign by \(\prod_r\epsilon_r\). This gives the invariant expression
\[
     m_{\mathcal O}=E[S\mid\mathcal O]=S\prod_r\tanh H_r,\qquad
     m=E[m_{\mathcal O}\mid A].
                                                                    \tag{4}
\]
Thus \(I(S;D\mid B)\le E j_0(m_{\mathcal O})\), with the binary information \(j_0\) of SEED71c. Also exactly
\[
 E[L_r\mid A]=1,\qquad
 E[L_r\mid A,S]=\frac{1-Sm}{1+Sm},\qquad
 E\big|E[L_r-1\mid A,S]\big|=2 E|m|.                               \tag{5}
\]
Indeed the image law under \(T_r\) preserves A and interchanges the two sign masses. Both are positive by equivalence at finite coupling. The last statement follows by averaging against the two masses \((1\pm m)/2\). This expresses an absolute error after the conditional integration. Taking absolute values before that integration can be expensive.

### 4. How much is lost by the orbit disclosure

For \(\beta\ge1\) apply SEED41e (3) on the M faces of each slice with \(c_p=1-\operatorname{Re}U_p\). Then
\[
 P(H_r<\beta M/2)
   \le \exp[-(\beta/4-\tfrac32\log 2)M].
\]
Here only a single transfer step is modified, taking j as time. The normalized convolution multipliers at half coupling decrease simultaneously, and the unchanged magnetic half weights preserve the order. Closing against the other steps bounds the normalized trace by the original one. Restoring the normalizations costs at most \(2^{3/2}\) per face. No conditional concentration is used.

Using \(1-\tanh^2 h\le4e^{-2h}\) for \(h\ge0\) and the product bound for numbers in \([0,1]\),
\[
 1-E m_{\mathcal O}^2
   \le s\left[4e^{-\beta M}
               +e^{-(\beta/4-\frac32\log 2)M}\right].               \tag{6}
\]
This tends to zero uniformly for \(s\ge8\) as \(\beta\to\infty\), since \(M=54s^2\). By continuity the actual upper estimate \(E j_0(m_{\mathcal O})\) tends to \(\log2\). Likewise \(\frac12 E|L_r-1|\ge E(1-L_r){\bf1}_{H_r\ge\beta M/2}\to1\) since \(E L_r=1\). Thus neither of the two versions with cancellation discarded gives small sign information, even at very large widths.

## Not done / not checked

**GAP:** For the actual sign one needs the mean inside (4) or (5), or control of the second term in (2) at the same pins. The separate unsigned information in (1) also remains open. Keep the cutoff first at fixed issued index and then the original outer returns. Nothing here establishes a physical gap or a nonzero lower bound on the original sign at physical width.

## Resume here

Test a smaller disclosure than the orbit in (4). In particular a thin set of projective observations might already suffice for sign recovery even when the corresponding unread Wilson integral remains uncontrolled.
