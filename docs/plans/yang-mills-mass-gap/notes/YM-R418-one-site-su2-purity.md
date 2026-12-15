# YM-R418. Full periodic SU(2) purity enclosed on a one-site spatial torus

## Result

With spatial coupling \(s=1/16\), the full periodic SU(2) purity at time periods \(2\) and \(4\) lies in \([0.986077981684,0.986157150860]\) at temporal coupling \(t=3/16\) and in \([0.975420220436,0.975629080882]\) at \(t=1/4\). The first interval is above \(e^{-1/45}\) and the second is below it. The traces include the neutral sector, all seven other center sectors, and every omitted spin. The proof uses the exact magnetic moments in a 15-state compression, an upper bound on leakage, and a positive upper bound on the infinite electric tail.

## Labels

**Conjectured** under the program's paper-proof convention for the full purity enclosures. An independent model-family source review accepted the spectral and enclosure arguments with minor clarifications. That review covered the submitted derivation and reducer at the first result, without rerunning the arithmetic or auditing the later hand checks. **Independently reproduced** for all 49 magnetic Haar moments, using a separate model family and a radial/Gram calculation that does not expand Cartesian cross products. This is deterministic arithmetic for one degenerate periodic geometry. The pass cannot be inserted in the physical seed theorem.

## Evidence

The registered design and predictions are at `d8a25a91`, the rational reducer at `a4058739`, and the unchanged independent moment oracle at `110ccaa9`. All three precede the run. The receipt records the six results and three rejected controls. Use the probability Haar measure and an electric normalization with leading constant eigenvalue one. A common transfer scalar cancels from \(Z_4/Z_2^2\).

### 1. The transfer and the retained space

On the one-site spatial torus, site gauge acts by simultaneous conjugation on the three loop holonomies. Write a link as a unit quaternion \((a_i,v_i)\). The spatial commutator of two links has real part \(1-2|v_i\times v_j|^2\), by taking the quaternion inner product of \(U_i U_j\) and \(U_j U_i\). The shifted magnetic factor is therefore
\[
 W=e^{-2sC},\qquad C=\sum_{i<j}|v_i\times v_j|^2,\qquad 0\le C\le3.
\]
Let \(D\) be the electric convolution restricted to gauge invariants. The Wilson transfer \(W^{1/2}DW^{1/2}\) has the same nonzero spectrum as \(A=D^{1/2} W D^{1/2}\). This is the equality of the nonzero spectra of \(XX^*\) and \(X^*X\). The physical temporal transfer on this geometry uses the same gauge averaging and spatial half weights as YM-R129, “Rank one on the full physical slice.”

The normalized eigenvalue on a link of spin \(j=k/2\) is \(r_k=I_{k+1}(t)/I_1(t)\). For the \(k_i\) position labels of the three links its eigenvalue is the product of the three \(r_{k_i}\). Each \(\operatorname{End}(V_{k/2})\) decomposes under conjugation into one copy of each integer angular momentum from 0 to \(k\). The invariant multiplicity for a link triple is the number of choices of one such integer per link satisfying the triangle inequalities, by successively coupling the three angular momenta. The center parities are the three values \(k_i\bmod 2\). There are no additional charged matter states.

Retain \(k_i\in\{0,1\}\). A chosen subset of nonzero \(k_i\) labels a center sector. In that sector one may take the product of the relevant scalar coordinates, each vector-pair dot product times the unused scalar coordinates, and the triple determinant if all three vector parts occur. With probability Haar the needed normalizations are powers of 2, divided by \(\sqrt{3}\) for a dot product or \(\sqrt{6}\) for a determinant. The dimensions by mask \(0,\ldots,7\) are \(1,1,1,2,1,2,2,5\). Independent center flips make the retained matrices block diagonal across the eight masks. Within a mask, the basis states have different scalar sign patterns. Since \(W\) is even in each \(a_i\), both matrices are diagonal in the chosen basis. Permutation invariance of \(W\) and the Haar measure justifies using the same moment table for states of the same type.

For a unit retained state \(\psi_i\), put \(w_i=\langle\psi_i,W\psi_i\rangle\) and \(w_{i,2}=\langle\psi_i,W^2\psi_i\rangle\). Then its transfer value is \(b_i=d_iw_i\), where \(d_i\) is its electric eigenvalue. To enclose both magnetic moments, expand \(e^{-x}\) through degrees 5 and 6 at each of \(x=2sC\) and \(x=4sC\). The integral remainder gives a lower and upper bound in that order for all \(x\ge0\). The Cartesian moment method uses \(\mathbb E\prod q_\alpha^{2m_\alpha}=\prod_\alpha(2m_\alpha-1)!!/\prod_{i=0}^{|m|-1}(4+2i)\) for each independent link. Odd moments vanish. The independent oracle instead integrates the scalar and radial factors separately and computes the dot-product Gram moments of three independent unit vectors by Gaussian triangular decomposition.

### 2. Upper bounds on the omitted blocks

Let \(P\) project onto the retained subspace and \(Q=1-P\). In block form write \(B=PAP\), \(F=QAP\), and \(G=QAQ\). Since \(0<W\le1\) and \(P\) commutes with \(D\),
\[
 0\le G\le D_{\rm hi},\qquad
 \|F\|_{\rm HS}^2
 \le \|D_{\rm hi}\|\sum_i d_i(w_{i,2}-w_i^2).
\]
For the second bound, apply \(F\) to each retained \(\psi_i\) and subtract \(w_i\psi_i\) from \(W\psi_i\) before applying \(Q\). In the code, an upper bound \(\ell\) on this squared norm uses the upper value of \(w_{i,2}\) and the lower value of \(w_i\). The reported \(\mathsf{mix}\) bounds one off-diagonal block. The second trace uses it twice.

For \(t\le1/2\), the Bessel series gives \(r_k\le a_k=(t/2)^k/(k+1)!\). To see this, factor out the first terms of \(I_{k+1}\) and \(I_1\); each term of the remaining series for \(I_{k+1}\) is at most its counterpart for \(I_1\). Thus \(\eta=a_2\) bounds \(\|D_{\rm hi}\|\) for the registered cutoff. The code encloses each \(r_k\) for \(k\le8\) by enclosing the two positive series separately through term 12 and summing a geometric majorant for the remaining terms.

Let \(H\) upper-bound \(\operatorname{Tr}D_{\rm hi}^2\). For spins through \(k=8\) use the exact invariant dimension in each parity sector. Beyond 8 use multiplicity bounded by \(\prod_i(k_i+1)\) and the single-link geometric majorant of \((k+1)a_k^2\). If \(X\) bounds the prefix sum and \(Y\) bounds the high single-link tail, then the remaining three-link sum is at most \((X+Y)^3-X^3\). The difference is increasing in both \(X,Y\) because it is a polynomial in them with nonnegative coefficients. The eigenvalue form of min–max gives \(\operatorname{Tr}G^2\le H\) from \(G\le D_{\rm hi}\).

### 3. The purity bounds

Let \(b_i^-\le b_i\le b_i^+\) be the compressed eigenvalue intervals. Positivity and min–max give \(\operatorname{Tr}A^4\ge\sum_i(b_i^-)^4\). The block identity gives \(\operatorname{Tr}A^2\le\sum_i(b_i^+)^2+2\ell+H\). These are the inputs to the lower purity bound, as in YM-R411's first retained-moment estimate.

For an upper purity bound, let \(b=\max_i b_i^+\). If \(b>\eta\), compare the quadratic form of \(A\) in a normalized vector split into its two blocks to
\[
 \begin{pmatrix} b & \sqrt{\ell}\\ \sqrt{\ell} & \eta\end{pmatrix}.
\]
Its largest eigenvalue is at most \(b+\ell/(b-\eta)\) by the square root inequality. The bound \(1\) also holds since \(D,W\le1\). Use \(1\) alone if \(b\le\eta\). Calling the resulting upper bound \(u\), min–max gives the lower excited weight
\[
 s_{\rm low}=u^{-2}\left(\sum_i (b_i^-)^2-\max_i(b_i^-)^2\right).
\]
The function \((1+\min(x,x^2))/(1+x)^2\) decreases on \(x\ge0\). It bounds the purity from above when \(x\) is the full vacuum-normalized excited weight, by YM-N06. Its value at \(s_{\rm low}\) therefore bounds the purity from above. The code compares its rational bounds to a rational enclosure of \(e^{1/45}\) before printing outward-rounded decimals. At \(t=0\) the electric factor is exactly rank one and purity one.

### 4. Hand bounds that decide the two nontrivial crossover fixtures

The classifications at \(s=1/16\) can also be checked without the computed moment table. Write \(b_0=\langle 1,W1\rangle\). For each unweighted Haar vector part, \(\mathbb E|v_i|^2=3/4\). Isotropy and independence give \(\mathbb E|v_i\times v_j|^2=(2/3)(3/4)^2\), so \(\mathbb E C=9/8\). The inequalities \(1-x\le e^{-x}\le1-x+x^2/2\) and \(C^2\le3C\) yield
\[
 55/64\le b_0\le907/1024.
\]
On every retained state, \(W\in[5/8,1]\) gives variance at most \(9/256\). This follows by taking the mean square deviation from the midpoint of that interval, an upper bound on variance.

**Pass at \(t=3/16\).** Put \(r=I_2(t)/I_1(t)\le3/64\). The retained excited second trace is at most \(3r^2+6r^4+5r^6<7/1000\). The retained first electric trace is \(1+3r+6r^2+5r^3<6/5\), and \(\eta=a_2=3/2048\). Hence \(2\ell<1/7500\). Even before gauge projection the per-link retained electric second trace \(X\) is at most \(1+4(3/64)^2<101/100\). Its omitted second trace \(Y\) is less than \(1/50000\): the first factorial-majorant term is \(9(3/2048)^2\) and the ratio of subsequent terms is at most \(1/1024\). Therefore \(H\le(X+Y)^3-X^3<1/16000\). If \(E\) bounds the combined retained excited trace, leakage and high trace, then \(E<9/1250\). Using only \(b_0^4\) in the lower purity numerator gives
\[
 \kappa\le2\log(1+E/b_0^2)<2/100<1/45.
\]

**Exclusion at \(t=1/4\).** In a single scalar excitation the density on its link is \(4a_i^2\). The vector's mean squared length in that link is \(1/2\), since \(\mathbb E a_i^2=1/4\) and \(\mathbb E a_i^4=1/8\) in unweighted Haar measure. Thus the three terms of \(\mathbb E C\) total \(7/8\) for each of the three single scalar excitations, and its magnetic entry is at least \(57/64\). The electric Bessel series gives \(r\ge(1/16)e^{-1/128}\ge127/2048\) using \(S_0(x)\le e^{x/2}\) at \(x=1/64\). Consequently \(b_i\ge(57/64)(127/2048)\) for these excitations.

The upper retained spectral edge is at most \(b=907/1024\), because all nonvacuum entries are at most \(r\le1/16\). Here \(\eta=1/384\) and the retained first electric trace is less than \(5/4\). Therefore \(b-\eta>7/8\) and \(\ell<1/8000\). The two-block upper bound yields \(\lambda_0<89/100\). Each of the three retained single scalar energies then contributes at least \((31/500)^2\) to the normalized excited second trace by min–max. With \(x=3(31/500)^2\), one has \((1+x)^2/(1+x^2)>45/44\ge e^{1/45}\), proving \(\kappa>1/45\). The inequality is sufficient irrespective of the other states. These hand checks establish the same two directions with looser bounds than the six-fixture arithmetic.

### Reproduction

From the evidence directory and with a scratch output directory:

```sh
python3 -I -B certify.py moments > "$out/moments.csv"
python3 -I -B haar_opus.py > "$out/independent.csv"
python3 -I -B certify.py check "$out/moments.csv" "$out/independent.csv"
```

The negative checks rejected a shortened moment table, a missing retained electric parity sector, and an omitted exterior spin-tail term. The positive and exclusion predictions all held. The two unclassified in advance fixtures at \(s=1/16\), \(t=3/16,1/4\) gave the pass and exclusion stated above.

### Post-review replay rule

The numerical method, registered fixtures and original outputs stay fixed. The review changed the inventory check to derive the expected sector sizes from angular momentum multiplicities. A stronger post-review check rejects a moment comparison that uses the same file or alias twice. Predict a byte-for-byte match of the two separately generated moment tables and the original six decisions, and rejection of the same-file control. Distinct filenames alone do not establish that the programs are independent; that comes from the preserved source and separate execution.

## Not done / not checked

GAP: The one-site geometry has spatial self-links in all three directions and an anisotropic coupling choice. It does not have the original short-side Wilson aspect, so no volume-propagation or continuum claim follows. The two computations that agree exactly concern the Haar moments. The full-trace interval derivation also passed separate source review. The entire interval reducer still has one implementation. The next finite check should retain the separate leakage and high-spin terms on a two-site spatial torus with genuine parallel bonds.
