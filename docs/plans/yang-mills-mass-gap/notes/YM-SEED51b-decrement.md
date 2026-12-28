# YM-SEED51b. Decrement of the same shared modes along two true arms

## Result

Keep the orthonormal family of SEED50b fixed from the middle to both ends. For observation distance \(k\ge C_0R\), the fraction of its initial squared prediction retained in trace on either arm is at most
\[
        C\left[(R/k)^{16}+R^{-32}+R^{16}/s^{12}+R^8/\beta\right]. \tag{1}
\]
The bound also holds for each diagonal entry and for any preselected sublist average. It gives a relative decrement on a high-dimensional subspace between one short and one long observation on each arm. We give the absolute budget, including both filter tails and the missing common directions. A positive finite control shows why a uniform conclusion on the whole normalized space needs more information.

## Labels

**Conjectured** pending independent review. **Source-claims** for SEED50, SEED50b and SEED51. The PI supplied the normalized matrix telescope. Paper only.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in SEED50-middle-interface SEED50b-shared-alignment SEED51-prediction
do
    git show be38f0ec7:"$N/YM-$f.md" | grep -n '^###'
done
~~~

### 1. The same reading at all distances

Use the middle \(S_i\) of SEED50 on the unselected Wilson torus. Take the upper time patches with spacing and margins at least a fixed sufficiently large multiple of \(R^3\), \(s\ge C_1R^3\). Use the central portion of the spatial face so that centers have all three spatial coordinates inside the unexpanded cube, with the same margin. There are \(N\ge c(s/R^3)^3\) centers. Work with R large and \(R^8/s^6+R^4/\sqrt\beta\) sufficiently small.

Write \(L_j\) for the original middle scalar probes, \(\mathcal F_{j-1}=\sigma(L_1,\ldots,L_{j-1})\), and put
\[
          u_j=L_j-E[L_j\mid\mathcal F_{j-1}],\qquad
          w_j=u_j/\|u_j\|_2 .
\]
This is exactly the SEED50b construction. Every previous reading uses only links based at distance at least \(c_2R^3\) from the center of j, since the temporal paths can be removed from those readings and the spatial paths stay within their own patches. SEED51 (1) gives
\[
  \|E[L_j-EL_j\mid\mathcal F_{j-1}]\|_2
                      \le C(R^{-16}+R^8/s^6+R^4/\sqrt\beta).        \tag{2}
\]
By the variance assertion of SEED51, \(\|u_j\|_2\) is bounded below uniformly. The family is centered and orthonormal in the common reading I.

Denote either sequence \(S_{i+k}\) or \(S_{i-k}\) by \(S^{(k)}\) for its available k. All its link anchors are at maximum distance at least k from each middle center. For the inward sequence this follows from the upper time coordinate alone. For the outward one at least one coordinate is on an expanded face. The positive and negative face distances remain at least k on the periodic lift since \(k\le s\) and the largest cube fits within length \(3s\) in a period of at least \(4s\). Apply SEED51 (1) at \(d=k\) to the original \(L_j\), and use (2) and contractivity for the subtracted random variable. Squaring proves
\[
              \|E[w_j\mid S^{(k)}]\|_2^2\le q(k),                 \tag{3}
\]
where \(q(k)\) is the minimum of one and the right side of (1) with a sufficiently large common constant. The choice of order, centering and normalization is unchanged as k varies.

### 2. Trace and a relative subspace estimate

Let \(w=(w_j)_j,\ v_k=E[w\mid S^{(k)}]\) and \(M_k=E[v_kv_k^{\mathsf T}]\). Then
\[
 M_0=I_N,\qquad M_k-M_{k+1}
       =E[(v_k-v_{k+1})(v_k-v_{k+1})^{\mathsf T}]\succeq0 .
\]
The Wilson separation identity gives \(E[v_k\mid S^{(k+1)}]=v_{k+1}\) by conditioning through the separating skin. The raw skin sigma fields need not be nested. The centered probes are gauge invariant, so orbit projection preserves the predictions. Consequently for every \(k\ge C_0R\),
\[
 \frac{\operatorname{tr}M_k}{N}\le q(k),\qquad
  \frac1N\sum_{j<k} E\|v_j-v_{j+1}\|^2\ge 1-q(k).                  \tag{4}
\]
The summation index in (4) is the step along the arm. These are actual ordinary expectations with no conditioning on a small-field event. They also apply with the same normalization to any sublist of the existing \(w_j\), keeping its original definitions.

For a relative statement assume also the short-window hypotheses of SEED50b, including sufficiently small \(e_R=R^{-1/2}+R^5/\sqrt\beta\). Choose one near distance \(h_\pm\ge2\) on each arm with \(h_++h_-\le R\) and far distances \(k_\pm\ge C_0R\). Use superscripts for the two sequences. By SEED50b (5) set \(t_\pm=C(h_\pm/R+e_R)\) so the diagonal of \(I_N-M^\pm_{h_\pm}\) is at most \(t_\pm\). The positive matrix
\[
              H=\sum_{\pm}(I_N-M^\pm_{h_\pm}+M^\pm_{k_\pm})
\]
has trace at most \(N b\) for \(b=\sum_\pm(t_\pm+q(k_\pm))\). For any \(0<\xi<1\) discard the eigenspace of H above \(\xi\), of dimension at most \(Nb/\xi\). On the same remaining subspace for both signs,
\[
    M^\pm_{h_\pm}-M^\pm_{k_\pm}
             \succeq(1-\xi)I_N\succeq(1-\xi)M^\pm_{h_\pm}.         \tag{5}
\]
These are inequalities of compressed quadratic forms. The subspace may depend on the true law. For \(b\to0\), taking \(\xi=\sqrt b\) when positive discards a vanishing fraction. This block decrement does not assert fixed decay at each step or allow choosing new probes midway.

### 3. How much of the physical test is paid

Use the finite operators A,C and the positive filters \(D_\alpha,E_\gamma\) of SEED50 on the interval with ends at \(k_\pm\). Let P project onto I and W onto the span of n chosen \(w_j\)'s, \(W\le P\). The letter n here counts probes. For finite arm operator errors \(\eta_-,\eta_+\), put
\[
              v_\pm^*=\min(1,(\sqrt{q(k_\pm)}+\eta_\pm)^2).
\]
By (3) and the true operator comparison in SEED50b §3,
\[
 \operatorname{tr}(W D_\alpha)\le\operatorname{tr}(W D)\le n v_-^*,
 \qquad
 \operatorname{tr}(W E_\gamma)\le\operatorname{tr}(W E)\le n v_+^* .
\]
Thus the part of \(\sqrt{D_\alpha}\sqrt{E_\gamma}\) with W inserted has squared Hilbert–Schmidt norm at most
\[
                p_W=\min(n v_-^*,n v_+^*, n^2 v_-^*v_+^*).
\]
Use contractivity for the first two bounds and the two Hilbert–Schmidt norms for the last. Explicitly put
\[
 p_{\rm rest}=\|\sqrt{D_\alpha}(P-W)\sqrt{E_\gamma}\|_{\rm HS}^2 .
\]
The physical comparison for the full interval of SEED50 (4) gives
\[
 G\le3\zeta+
   \left(\sqrt{p_W}+\sqrt{p_{\rm rest}}+
                    \rho\sqrt{d_\perp e_\perp}\right)^2
        +\alpha\operatorname{tr}E+\gamma\operatorname{tr}D_\alpha . \tag{6}
\]
Here \(\zeta\) pays centering and finite transport, and the \(\rho\) term uses the remaining corner channel of SEED50. The triangle inequality charges all mixed terms. There is no trace-normalization factor in (6).

For example take \(R=\lfloor\beta^{1/40}\rfloor\), \(s\ge C_1 R^4\) and \(k_\pm\ge R^3\) as \(\beta\to\infty\). Then \(q(k_\pm)=O(R^{-32})\). With \(\eta_\pm=O(R^{-16})\), any chosen \(n=o(R^{32})\) available modes cost \(p_W=o(1)\). The absolute cost for the whole list need not vanish if s grows much faster. Even the full list spans only a specified patch subspace of I.

### 4. A coherent direction missed by diagonal bounds

Here is a finite control of the bookkeeping, with different interactions from Wilson. At the middle take N independent fair signs \(w_j\), so they are already normalized innovations in any order. Given them, the two distant arm signs are independent with conditional means
\[
       E[Y_\pm\mid w]=a\sin\left(N^{-1/2}\sum_j w_j\right),
                           \qquad 0<a<1 .
\]
The law is strictly positive. Each sign is marginally fair. Even given all other middle coordinates and both arm signs the conditional mean of \(w_j\) is \(O_a(N^{-1/2})\). In fact the log odds between its two values are bounded in magnitude by \(4a/((1-a)\sqrt N)\), by the Lipschitz constant of each log factor. This also bounds prediction from any subreading of those variables.

On either arm,
\[
       E[w_j\mid Y_\pm]=c_N Y_\pm,\qquad
       c_N=a\sin(1/\sqrt N)\cos(1/\sqrt N)^{N-1}.
\]
Use independence to evaluate the characteristic function of the signs. Thus \(M=c_N^2\mathbf 1\mathbf 1^{\mathsf T}\) has diagonal of order \(1/N\) but top eigenvalue tending to \(a^2/\mathrm e\). The shared direction is the same on both arms and the unfiltered overlap tends to \(a^4/\mathrm e^2\). Positive physical predictions for every individual coordinate can be tiny while a combination survives. No conclusion about the occurrence of such a combination in SU(2) is intended.

## Not done / not checked

**GAP:** The loss is for the stated angular and spatial probes. It does not control \(p_{\rm rest}\), the corner remainder, or the full trace tails at the required absolute scale. In particular (4) cannot be inserted as an operator upper bound \(M_k\preceq q(k)I_N\). At physical width keep \(s=\lceil L_{\rm phys}/a_{\rm mesh}\rceil\), the issued coupling and the cutoff first at each outer index followed by the same outer returns. Check the example's size assumptions on that family before using its powers. No inference about other masks or a continuum gap follows.

## Resume here

For the coherent part, test a fixed spatial combination of patch innovations. A useful estimate should keep the signed sum of its Wilson errors before taking second norms and control correlations of those errors between disjoint patches. Replacing that norm by a sum of individual bounds incurs precisely the possible loss in §4.
