# YM-GLUE6m. Finite period bounds for reflected Wilson shell moments

## Result

Given the reflected-product criterion of GLUE6ja, one finite base size for each numerator and a finite list of **pure Wilson** partition functions suffice to bound the required roots on all larger fitting tori. The extra cost for growing one axis is the logarithm of an inverse purity per block, divided by the moment power. Equation (8) gives a version using only two sizes of the unweighted torus even for growth in all four axes.

There is no assumption of a gap or a thermodynamic free energy in this reduction. The finite weighted inputs at the target coupling remain unknown.

## Labels

**Conjectured** pending independent paper review. The application uses the GLUE6j variance criterion and assumes the reflected-product step specified in §1, given separately at GLUE6ja be48653eb. The thermal comparison below stands on its own for every bounded nonnegative template. No measurements.

## Evidence

I checked the reflected-product interface in GLUE6ja at be48653eb and used the path moment and rate conventions at 8a32c425f, the shared-face geometry in R111 §2 and the distinction in the withdrawal of R552ap between full torus reflections and finite-list folds. No local truncation of a reflection identity is used.

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
git show be48653eb:"$N/YM-GLUE6ja-static-chessboard-odds.md" | tail -121
sed -n '88,125p' "$N/YM-GLUE6j-martingale-shells.md"
sed -n '50,70p' "$N/YM-R111-pinned-layer-long-range-order.md"
head -12 "$N/YM-R552ap-local-reflections.md"
~~~

### 1. Exact input from the path comparison

Take a periodic rectangular Wilson lattice with \(2n_i\) blocks in axis \(i\), each of width \(w_i\) lattice steps. Use integer \(n_i\ge1\), \(w_i\ge3\). The number of blocks and sites per block by volume are
\[
               B(n)=\prod_i(2n_i),\qquad W=\prod_i w_i .
\]
A template \(F\) is a bounded nonnegative function of oriented links whose two endpoints lie in the **closed** reference block \(\prod_i[0,w_i]\). Read it on each block \(j\) by sending reference coordinate \(a_i\) to \(j_iw_i+a_i\) for even \(j_i\), and \(j_iw_i+w_i-a_i\) for odd \(j_i\), modulo the period. Pull back link variables on directed edges, using the inverse for a reversed direction. Denote the reading by \(F^{[j]}\). Keep all reflected boundary frame data. In particular a reflected occurrence of an asymmetric mask need not coincide with a translated occurrence. Different origin conventions can be absorbed into the reference template and a translation of the torus.

Let \(Z_F(n)\) be the integral against normalized product Haar of
\[
       \exp\left(\beta\sum_p \operatorname{Re}U_p\right)
                                  \prod_j F^{[j]} .
\]
Write \(Z_1\) for the unweighted Wilson partition function. Define pressures and the required root by
\[
 P_F(n)=B(n)^{-1}\log Z_F(n),\qquad
 \log b_F(n)={P_F(n)-P_1(n)\over L}.                              \tag{2}
\]
First take strictly positive templates. The zero case follows by adding a positive constant and taking it down to zero at each finite set of sizes, or directly from the trace bound below.

The path application assumes the following interface. Use one template \(F=q_{\rm mask}^{\,L}\) per required mask and unfolding convention, or a pointwise upper bound, with \(q\) from GLUE6j (3). For a path of \(k\) transitions the expectation of its product of costs is bounded by a product of \(k\) corresponding roots \(b_F(n)\). This is the full-torus chessboard and color Hölder step of GLUE6ja §§3–5. Its \(\ell_i,m_i,M,\mathfrak z(F)\) correspond here to \(w_i,2n_i,B(n),b_F(n)^L\). The comparison here accommodates \(L=5^4,\ w_i=5s\) and also \(L=3^4,\ w_i=3s\) whenever that closed-block version of the step is used. These give respectively cell counts divisible by ten or six. The factor \(L\) appears in the template and in (2), exactly once each. Only the thermal bound on these roots is proved here.

### 2. Alternating slabs with the correct integration measure

Fix one direction \(i\) and all transverse block counts. Cut at the site planes orthogonal to \(i\) between consecutive blocks. A boundary datum consists of **all tangential links** in that plane, with product probability Haar \(d\sigma\). A slab of width \(w_i\) has both boundary data \(\sigma,\tau\). Integrate over the remaining links, including every normal link starting on the first plane up to those ending at the last plane. Include every plaquette in the slab with weight one except those lying wholly in an end plane, which receive weight one half in the exponent. Include the full product of templates belonging to the slab, one per transverse block. Let \(K(\sigma,\tau)\) be this even-slab kernel. It is bounded and Hilbert–Schmidt on the space of boundary data.

A neighboring odd slab gives \(K(\tau,\sigma)\) in the same coordinates. Indeed reflection in the common plane interchanges the two faces, fixes tangential link orientation on each corresponding plane, inverts normal links on reversed edges, and preserves real plaquette traces and Haar measure. It changes exactly the \(i\)-parity of the unfolding. There is no demand for a symmetric \(K\). Templates on two adjacent slabs may both read the same boundary link. The two readings are multiplied and that link is integrated just once. Only Wilson plaquette exponents on the common plane are halved.

In particular with \(A=KK^*\) on the full boundary space,
\[
                    Z_F(n)=\operatorname{Tr} A^{n_i}.             \tag{3}
\]
For one pair this is the squared Hilbert–Schmidt norm. For additional pairs it follows by cyclic integration of the bounded slab kernels. The operator \(A\) is positive trace class and depends on the transverse sizes, \(F\), \(w\) and the coupling, independently of \(n_i\). The same formula holds for \(Z_1\) with its own operator. No gauge projection, ground eigenvalue normalization or cancellation of a boundary volume is inserted.

### 3. One-axis price

Write \(B_\perp=\prod_{j\ne i}(2n_j)\) and temporarily show just the axis being varied. From the decreasing sequence norms of the nonnegative eigenvalues in (3), for \(n\ge m\),
\[
                 P_F(n)\le P_F(m).
\]
For the **pure** operator \(A_1\),
\[
 \big(\operatorname{Tr}A_1^n\big)^{1/n}
 \ \ge\ \|A_1\|
 \ \ge\ \left({\operatorname{Tr}A_1^{2m}\over\operatorname{Tr}A_1^m}\right)^{1/m}
                                                                    \tag{4}
\]
where the last power acts on the entire quotient. Indeed each eigenvalue to power \(2m\) is bounded by \(\|A_1\|^m\) times its \(m\)-th power. Thus
\[
 \begin{split}
      P_1(n)&\ge 2P_1(2m)-P_1(m),\\
 \log b_F(n)&\le\log b_F(m)+{2\over L}[P_1(m)-P_1(2m)]\\
             &=\log b_F(m)+{1\over 2mB_\perp L}
                                   \log{Z_1(m)^2\over Z_1(2m)} .  \tag{5}
 \end{split}
\]
The last logarithm is the negative log purity of \(A_1^m/\operatorname{Tr}A_1^m\). The denominator uses the actual transverse sizes. The direction of the bound would be wrong if one simply replaced the larger pure pressure by the base pressure in (2).

### 4. Several directions and just two pure sizes

Choose \(d\) axes to grow, with \(1\le d\le4\). Fix the other axes. For any full vector \(m\) of base pair counts, let \(m^{(j)}\) double its first \(j\) growing axes in a chosen order, \(m^{(0)}=m\). For \(n_i\ge m_i\) on the growing axes, repeated use of (4) gives
\[
 P_1(n)\ge 2^d P_1(m^{(d)})-
                 \sum_{j=1}^d 2^{j-1} P_1(m^{(j-1)}).             \tag{6}
\]
At step \(j\) the positive branch has the preceding axes doubled and the remaining ones still at their large sizes. Its lower comparison generates a doubled branch with twice the coefficient and a subtracted base branch. On this subtracted branch upper-bound the pressure by shrinking every still-large axis to its base count using (3). This gives precisely the indicated negative coefficient. In the numerator apply monotonicity to every growing direction. Subtracting (6) gives
\[
 \log b_F(n)
 \le\log b_F(m)+{1\over L}\sum_{j=1}^d 2^j
               \left[P_1(m^{(j-1)})-P_1(m^{(j)})\right].          \tag{7}
\]
All the differences are nonnegative and use pure Wilson integrals. One may minimize over axis orders. A simpler, weaker bound is
\[
 \boxed{\quad
 \log b_F(n)\le {P_F(m)+(2^d-1)P_1(m)-2^d P_1(m^{(d)})\over L}.
 \quad}                                                         \tag{8}
\]
The pure doubled torus has \(2^d B(m)\) blocks. In particular if \(U_F,U_1\) upper-bound the two base integrals and \(D_1>0\) lower-bounds the doubled pure integral, a sufficient exact test is
\[
               79^{L B(m)} U_F U_1^{2^d-1} < D_1 .               \tag{9}
\]
For an implementation the three integrals must have consistent Wilson normalization and Haar convention. Multiplication of each by an identical factor per lattice site cancels exactly. If logarithmic estimates on these integrals have absolute errors \(e_F,e_1,e_D\), the upper charge on the right-hand side of (8) is \([e_F+(2^d-1)e_1+e_D]/[L B(m)]\). A uniform multiplicative template underestimate by at most a factor \(e^\eta\) per block needs the additional charge \(\eta/L\) if absent from \(e_F\). A small error on an unweighted trace alone does not control the tilted trace.

### 5. Checks, volume regime and scale

For \(F\) constant \(c^L\), the exact \(b_F=c\) is independent of size. The difference in (5) is precisely the conservatism of separating numerator and denominator. For \(\beta=0\), all pure pressures vanish, so the constant-template check is exact. At fixed mesh the excess in (8) over \(\log b_F(m)\) tends to zero as all growing base counts increase. In fact
\[
 0\le P_1(m)-P_1(m^{(d)})
       \le 3\beta W\sum_{i\ {\rm growing}} {1\over m_i w_i}.       \tag{10}
\]
To see the upper estimate, label links by their positive anchors and compare the larger torus to \(2^d\) disjoint periodic base copies on the same anchor variables. Only squares crossing a base seam in a doubled direction can change. For direction \(i\) there are at most three such orientations per anchor on the last site layer of each base copy, a fraction \(1/(2m_i w_i)\) of the anchors. Changes cost at most \(2\beta\) per square, and division by the number of large-torus blocks gives (10). The lower estimate follows from (3). This seam count is a check at fixed mesh. It can be a poor estimate on a running family.

For example, take the strong-coupling calibration in GLUE6j §5 at \(\beta\le1/18,\ s=32\) with the closed-block convention \(w_i=96,\ L=81\). There \(q\le1/16383\) pointwise, so \(b_F(m)\le1/16383\). With \(d=4,\ m_i=32768\) the additional logarithmic charge in (8) is at most
\[
 \frac{16}{81}\cdot\frac{3}{18}\cdot4\cdot\frac{96^3}{32768}
 =\frac{32}{9}.
\]
Thus even this coarse comparison passes since \(79e^{32/9}<79\cdot3^4<16383\). This is an arithmetic check on the finite criterion. Direct use of the uniform small-coupling bound avoids these very large base sizes.

If (9) holds with uniform slack in the **root** for all required templates, write \(\bar b<1/79\) for a common upper root. Given the interface of §1, GLUE6j (7)–(9) give
\[
               m_{\rm lat}\ge {\log(1/(79\bar b))\over 2s}.
\]
For \(d=1\) with time the only growing axis, this covers the time return at the chosen transverse sizes. For \(d=4\) it covers all fitting tori above the four base counts. Take the time period to infinity first at fixed separation and spatial torus, then let the separation increase. No arbitrary torus shape or reversed limit is covered. In physical units divide by \(a\), the lattice spacing. At bounded positive physical cell width \(as\), fixed slack suffices for a positive lower bound on these tori. If spatial base counts must grow without bound, the minimum physical spatial sides \(2a w_i m_i\) can also diverge. In particular the \(O(\beta s^3/m_i)\) cost in (10) for comparable widths cannot be treated as cutoff independent. A proof for fixed physical spatial sizes would need actual pure ratios or a stronger comparison there.

## Not done / not checked

**GAP:** no target-coupling estimate on the tilted integrals or uniform control of the pressure differences along a cutoff family. This argument does not replace a reflected product by a free-boundary moment, apply a chessboard inequality to an induced law, or identify the result with a continuum reconstruction.

## Resume here

Verify the adjoint pairing, negative branches in (6) and block counts in (9). The minimal time-only comparison holds the spatial torus fixed and uses two pure periods with one weighted numerator. A first certificate would need rigorous errors for all three integrals and a uniform template bound or a certified cover of the required templates.
