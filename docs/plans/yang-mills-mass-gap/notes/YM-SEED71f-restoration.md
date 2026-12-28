# YM-SEED71f. A balanced sign on the cut and the cost of restoring its shell

## Result

Use the ordinary Wilson law of SEED71e. Write \(B=(P,W,[K])\) and \(S=\pm1\) for the residual center sign. Remove all transverse shell links at \(0<x_j<k\), leaving \(D_k\) as in SEED71c. Put \(D_{\partial,k}=D_\partial\cap D_k\) for the part retained from SEED71d's sufficient set and \(\mathcal C=(B,D_{\partial,k})\).

* The true conditional sign bias at \(\mathcal C\) is uniformly small for a logarithmic cut in units of \(1+6\beta\).
* A **single fixed parity** \(T=T(\mathcal C,A)\), using finite projective labels A from F, predicts S even on this smaller reading. The labels alone are sign blind at B. Thus averaging the parity over the actual label law at \(\mathcal C\) exhibits near cancellation.
* Keep this parity fixed while adding back \((108s^2+27s-1)(k-1)\) coordinates after removing independent frames. The squared full posterior bias equals a sum of signed conditional row gains, up to the cut error and **one** decoder error. Section 5 reduces those gains to finitely many one-link tests with explicit error. Their averages over actual histories remain unpaid.

## Labels

**Conjectured** pending independent review. **Source-claims** for SEED60 and SEED71 through 71e. The PI supplied the merged-terminal matching construction and the posterior average and entropy comparisons, the modified perimeter and the inward frame count. Paper only.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in R98-time-columns-hamiltonian SEED60-rotation SEED71-actual-pins SEED71c-sign SEED71d-blanket SEED71e-prism
do
    git show 79751c191:"$N/YM-$f.md" | grep -n '^#'
done
~~~

### 1. Uniform balance on the raw cut

Take \(s\ge8,\ 1\le k\le s\). Put
\[
    q=e^{-k/(1+6\beta)},\quad f(q)=(1+q)/(1-q)^3-1,\qquad
    u=\tanh\big(73s^3\operatorname{artanh} f(q)\big)
\]
when \(f(q)<1\), and set \(u=1\) otherwise. Then
\[
                   |E[S\mid\mathcal C]|\le u\quad\text{a.s.}      \tag{1}
\]
Use SEED71c §3 with the **raw** cut, including the shell outside the sufficient set. With all \(73s^3\) bridges also removed the sign is conditionally fair. On adding each product, the one-line conditional Fourier coefficient in dimension d has operator norm at most \(q^{d-1}\) for each sign, even at the actual previous readings. Indeed one can condition on the complement of that line and then mix as in SEED71c §2. Absolute summation of the Fourier inversion bounds the density's deviation from one by \(\sum_{d\ge2}d^2q^{d-1}=f(q)\). The two sign likelihoods therefore have ratio in \([(1-f)/(1+f),(1+f)/(1-f)]\) per step when \(f=f(q)<1\). Multiply the odds and use the independent Haar internal frames conditional on the products and exterior. This proves the bound first at \((B,D_k)\), hence also (1) by the tower property. There is no independence premise between lines.

### 2. A decoder that omits the missing transverse rungs

Use the prism of SEED71e with \(1\le m\le\min(s,c_0\beta^{1/3})\), \(1\le l\le s\), taking \(c_0\) sufficiently small. Add breaks at \(x=x_j=k\) and \(t=2s-1\) before subdividing. First take the raw cut \(D_k\). Use a projective net of radius \(1/64\) in place of \(1/8\). The same size and neutrality bounds hold.
\[
          \log|\operatorname{range}(A)|\le C(1+s/m)^2l,\qquad
                          I(S;A\mid B)=0.                         \tag{2}
\]
The only missing D edges on this grid are z rungs at \(t=2s\) and grid nodes \(0<x<k\). Indeed on \(0\le x<s,\ 0\le t<2s,\ 0\le z<l\) the anchors are in F, and the entire longitudinal top is retained. Earlier P and D parts of the detours are outside the open cut. For each missing rung, the three other edges of its elementary time square immediately below it are in F. All three are grid segments of length one. None uses the bottom rotations. Form a candidate for its projective transport from the three bin lifts along the detour. Whenever the elementary square chord is at most \(1/16\), this candidate up to sign differs from the true rung by at most
\[
                            3/64+1/16=7/64.
\]

For each z step start at the exact top rung at \(x=0\). Determine each missing rung's sign successively going right. Choose the sign making the real part around the top strip from the preceding grid node positive, using the known longitudinal links and the previous chosen rung. Break ties deterministically. If the true strip chord is at most \(1/2\), its real part is at least \(7/8\). With the correct candidate signs the two rung errors cost at most \(14/64\), so the decision is unambiguous. Only the sign is propagated. The error in the new candidate itself stays at most \(7/64\), with no sum over preceding steps. The rung at k and all later rungs are known.

There are at most \(kl\) missing rungs. Each comparison strip has width one and length at most m. SEED60 (1) for these strips and the elementary squares bounds the probability of any failed chord condition by \(Ckl e^{-c\beta/m}\). Off that event the chosen top lifts all have positive comparison signs with errors below \(1/8\). Therefore the lateral cochain is still zero and every edge meets the error requirement of SEED71e §3. On a top rung the reconstructed sign is correct relative to the true transport, even though the actual transport is omitted. The Hamming decoder with these inputs gives a deterministic sign T satisfying
\[
           \Pr(T\ne S)\le
              C(1+s/m)^2 e^{-c\beta l/m^2}+Ckl e^{-c\beta/m}
              =:\eta .                                            \tag{3}
\]
Include the failed local events by a union bound. The connected-face argument uses the original unconditional estimate SEED71e (4) on deterministic faces. It is never conditioned on successful rung reconstruction.

Here is an exact matching implementation of the minimization. For \(l\ge2\) omit the lateral faces with forced zero bit, paying their constant disagreement. Put a vertex at each cube, joining adjacent cubes by their common face, and attach first- and last-section faces to corresponding terminals. The measured face bits a on these edges are corrected by \(a+\widehat b\) modulo two. The required odd vertices of the correction among cubes are exactly the odd vertices of a. The terminals have free individual parity. Merge them for the optimization, giving the merged vertex the parity forced by the degree sum, while keeping the original edge labels. The required odd set now has even size. Find a minimum matching of this set with shortest-path distances, then take the mod-two sum of the matched paths. This is an optimal unit-cost join because every join decomposes into paths pairing odd vertices and cycles, and every such matching gives a join of at most its cost. The first-section labels give the output parity after correction. For \(l=1\) take the measured bits directly.

#### The cut of the sufficient set

For the rest of the proof use the following modification, suggested by the PI. It gives T at the smaller \(\mathcal C,A\). Complete-shell sufficiency alone would not justify this after the erasure.

In \((t,x)\) take a polygon whose bottom includes the original K. Use this complementary path between its endpoints.
\[
 \begin{gathered}
 (0,0),\ (0,-s),\ (s,-s),\ (s,-s-1),\ (2s,-s-1),\\
 (2s,2s),\ (s-1,2s),\ (s-1,2s-1),\ (0,2s-1),\ (0,s).
 \end{gathered}
\]
Extrude in z as before, with extra breaks \(t=s-1,\ x=2s-1\), keeping all grid cells in the polygon. The same top comparisons apply. Here are the raw-edge checks.

* On the left the path to \((s,-s)\) is in P. Its next step is the reverse j edge at \((s,-s-1)\), which shares a face with a free time edge at \((s,-s)\). The outer vertical column is in \(D_\partial\) via the parallel free neighbors one step inward.
* On the right the outer column down to time s has the same inward witnesses. Its last time edge, based at \((s-1,2s)\), shares a face with the free j edge at \((s,2s-1)\). The remaining path is in P.
* The top j edges based at \(-s\le x<2s\) have free neighbors one time step below. At \(x=-s-1\) the top j edge shares a plaquette with the time link at \((2s-1,-s)\). Thus even this corner step is in \(D_\partial\). All these longitudinal observations remain after cutting.
* The z rungs along the detour are in P or have the same parallel inward witnesses in F, apart from the erased interior top rungs and four corners. At \((s,-s)\) use the three P edges going down one time step, across and back. At \((s-1,2s)\) use the three P edges going one x step inward, across and back. At the two outer top corners use one x step toward the interior, across and back, using the checked top j links and the adjacent retained z link. These adjacent rungs have x coordinates \(-s,2s-1\). The four signed detour transports approximate the missing rungs to chord \(1/8\) except with probability \(Cl e^{-c\beta}\) by SEED60 (1). No sign choice based on the hidden field is needed.
* Inside this polygon the anchors with \(-s\le x<2s,\ 0\le t<2s\) belong to P or F. The extra outer columns occur only on the checked parts of the boundary and the one-cell extensions with their horizontal connecting links. For the latter, j edges based at \(x=-s-1\) at \(s\le t<2s\) have the same time-edge witness as the first left step. Those based at \(x=2s-1,\ s-1\le t<2s\) belong to P or F. Thus every trial lift uses only the retained readings or the projective labels of F. Subdivide on the indicated ownership changes.

The perimeter sign, lateral zero condition and cube telescoping of SEED71e hold on this product of a tiled polygon with an interval. Its first-section count and maximum cube incidence obey the same bounds. The added corner error is absorbed by (3). In particular, (2)–(3) hold for this version of T, which uses \(D_{\partial,k}\) and makes no call to an erased link.

### 3. Hiding the projective data

The conditional mean \(p_0=E[T\mid\mathcal C]\) uses the **true** distribution of A at each cut history. By (1) and conditional Jensen,
\[
 E|p_0|\le u+2\eta,\qquad E p_0^2\le u^2+4\eta.                   \tag{4}
\]
For any larger reading \(\mathcal H\supset\mathcal C\),
\[
 \left|E\left[(E[S\mid\mathcal H])^2\right]-E\left[(E[T\mid\mathcal H])^2\right]\right|
      \le4\eta,\qquad
 |H(S\mid\mathcal H)-H(T\mid\mathcal H)|
      \le h_{\rm bin}(\min(\eta,1/2)).                             \tag{5}
\]
The first inequality uses \(|v^2-w^2|\le2|v-w|\) on \([-1,1]\). The second follows from the two orders for the joint entropy, since each sign is determined by the other and the error bit. In particular
\[
 I(S;A\mid\mathcal C)\ \ge\
     \log2-(\log2)u^2-h_{\rm bin}(\min(\eta,1/2)).
\]
Use SEED71c (4) and (1) for the first conditional entropy, and (3) for the second. This holds together with (2).

When \(k=\lceil5(1+6\beta)\log s\rceil\le s\), (1) gives \(u=O(s^{-2})\). For \(s,\beta\to\infty\), \(\log s=O(\beta)\), take m a small constant times \(\beta^{1/3}\) rounded down and \(l=\lceil C_1(m^2/\beta)\log(2+s)\rceil\vee1\) fitting in s. The first term in (3) is \(O(s^{-2})\) for large enough \(C_1\). The second is polynomial in \(\beta\) times \(e^{-c'\beta^{2/3}}\). These choices give \(u+\eta=o(1)\). They do not assume that a particular issued family has these growth rates.

### 4. Restoring only the relevant coordinates

Let \(R=D_\partial\setminus D_{\partial,k}\) as in SEED71d §2. The \(27s^2\) inward normal links per erased level have endpoints inside the transverse box \([-s,2s-1]^3\) with at least one coordinate equal to \(-s\). At such a vertex the only incident \(D_\partial\) links are the q incoming normals, one per low coordinate. No P, Q or prism edge is incident. In particular the prism has \(0\le t\le2s\), missing the low time plane \(-s\) on the \(4s\) circle, and both transverse spatial coordinates are nonnegative there.

Take one pivot normal per such vertex. Site rotation at the endpoint by its pivot value sets that link to identity and sends the other normals there to \(U_i U_{\rm pivot}^{-1}\). All pivot tails are outside the transverse box. At fixed pivots this Haar change on remaining links preserves the action in the new coordinates with pivots set to identity. The old pivots therefore factor as independent Haar, and neither S, T nor \(\mathcal C\) uses their frames. This removes \((3s)^3-(3s-1)^3=27s^2-9s+1\) coordinates per level without changing any terminal posterior. There remain \(9s-1\) relative normals, the \(108s^2\) tangents and \(18s\) mixed corners, per level.

Order these \(N=(108s^2+27s-1)(k-1)\) remaining links arbitrarily in advance. Let \(\mathcal H_0=\mathcal C\), and \(\mathcal H_i\) include the first i in the new coordinates. At the next link e, write \(h=\mathcal H_{i-1}\), \(p=E[T\mid h]\) and \(b\in\mathbb R^4\) for its total staple field, including the factor \(\beta\). Thus \(|b|\le6\beta\). All of h, T and b are measurable off e. In particular the parity algorithm makes no direct use of a restored link. Write
\[
 k_b(v)=\frac{e^{b\cdot v}}{\int e^{b\cdot w}dw},\qquad
 Q_h(v)=E[k_b(v)\mid h],\qquad
 C_h(v)=E[(T-p)k_b(v)\mid h].
\]
All integrals over a quaternion use probability Haar. These conditional expectations use the actual Wilson law, after the independent frame removal. The one-link conditional density at h is \(Q_h\) and the update to p at v is \(C_h(v)/Q_h(v)\). Define
\[
     \mathcal E=\sum_{i=1}^N E\int C_h(v)^2/Q_h(v)\,dv,\qquad
     M=E[S\mid B,D].
\]
No independence between the links is needed to obtain
\[
 \begin{split}
       \mathcal E -4\eta &\le E M^2
                              \le\mathcal E+u^2+8\eta,\\
       \tfrac12 E M^2 &\le I(S;D\mid B)\le(\log2) E M^2 .
 \end{split}                                                       \tag{6}
\]
Indeed the squared increments sum to \(E[E[T\mid\mathcal H_N]^2]-E p_0^2\) by martingale orthogonality. Apply (4) and (5) at the two ends, SEED71d (1) for terminal sufficiency, and SEED71c (4) for the fair sign. In particular there is no \(N\eta\) error. The variance gain uses the signed average over b **before** squaring.

### 5. A finite set of moments for each conditional row

Work first at a fixed history h. Let \(E_0[\cdot\mid h]\) denote conditional expectation in the same pivot coordinates with exactly the faces incident to e omitted. Set
\[
 a(v)=E_0[e^{b\cdot v}\mid h],\qquad c(v)=E_0[T e^{b\cdot v}\mid h],
 \qquad Z=\int a.
\]
The omitted law is equivalent at a finite regulator and h does not read e. As in SEED71d (3), \(Q_h=a/Z,\ C_h=(c-pa)/Z,\ p=(\int c)/Z\). Thus the exact conditional gain is
\[
               \frac1Z\int\frac{c(v)^2}{a(v)}\,dv-p^2.             \tag{7}
\]
Using raw polynomial moments of b in the **ordinary** conditional law in this formula would miss its one-link normalizer.

For \(0<\epsilon\le1/2\) choose an integer
\[
            d\ \ge\ \max(24\mathrm e\beta,\log_2(1/\epsilon),1).
\]
Replace the exponential in both moments by
\[
             e^{-6\beta}\sum_{r=0}^{d-1}
                        \frac{(6\beta+b\cdot v)^r}{r!}.
\]
The fractional loss is at most \(\epsilon\) by the Poisson upper tail \((\mathrm e x/d)^d\) for \(x\le12\beta\). Hence \((1-\epsilon)a\le\widetilde a\le a\), \(|\widetilde c-c|\le\epsilon a\) and \(|\widetilde c|\le\widetilde a\). The map \((a,c)\mapsto c^2/a\) has partial derivatives bounded in absolute value by 1 and 2 on this cone. Its integral changes by at most \(3\epsilon Z\). Replacing the normalizer then costs at most another \(\epsilon\) in the normalized first term, since \(\int\widetilde c^2/\widetilde a\le\widetilde Z\). The two normalized means differ by at most \(2\epsilon\), so their squares differ by at most \(4\epsilon\). In total the cost is at most \(8\epsilon\) per row. This uses no minimum pin probability or lower bound on Z.

The needed data are the two lists of conditional moments of \(b^\alpha\) and \(T b^\alpha\), \(|\alpha|<d\), in this omitted law. There are \(2\binom{d+3}{4}\) entries before eliminating redundancies. The remaining Haar integral of the rational function is definite once these entries are given. For example, to make it a finite sum, use a partition into cells of chord diameter \(\Delta\), taking one representative and the exact Haar mass in each. On the unit ball the polynomial tilt has gradient norm at most \(6\beta\) times itself since its differentiated series is a shorter nonnegative sum. Therefore for \(\widetilde a,\widetilde c\) both gradient norms are at most \(6\beta\widetilde a\). Each of \(\widetilde a,\widetilde c,\widetilde c^2/\widetilde a\) changes across a cell from a point v by at most \(18\beta\Delta e^{6\beta\Delta}\widetilde a(v)\), integrating along the straight chord. Thus when \(\Delta\le\epsilon/[100(1+\beta)]\), the absolute quadrature errors are each at most \(\epsilon\widetilde Z\). The normalized first term changes by at most \(2\epsilon\), and the square of the normalized mean by at most \(4\epsilon\), by the same ratio comparison with positive cell weights. A finite partition exists by compactness.

Sum the approximations of (7) over the **original** histories. Even with the displayed quadrature the total additive error in \(\mathcal E\) is at most \(14N\epsilon\). Taking \(\epsilon=s^{-5}\) costs \(O(s^{-2})\) for \(k\le s\) with degree \(O(1+\beta+\log s)\). Exact conditional moment evaluation and history averaging have not been replaced by a finite sample.

## Not done / not checked

**GAP:** In the stated regime \(u+\eta=o(1)\), vanishing full sign information is equivalent to \(\mathcal E=o(1)\). The estimates give no such bound on the signed conditional row moments. The unsigned term \(I(W,[K];D\mid P)\) is separate. Check all growth assumptions first at each fixed issued index as the cutoff is removed and then on the prescribed outer returns. No continuum gap or numerical result is asserted.

## Resume here

Test whether the covariance in §4 can be localized in the hidden sector without conditioning on the decoded sign. A useful inequality must keep the same T and account for all N row gains under their actual histories.
