# YM-SEED71b. An actual obstruction in the three one-bit Wilson masks

## Result

Keep the ordinary pure SU(2) law of SEED71. Let \(s\ge\lfloor\beta^{1/12}\rfloor^2\) at sufficiently large \(\beta\), and put
\[
            J=\min(s,\lfloor\beta^{1/3}\rfloor),\quad
            m=\lfloor J^{1/3}\rfloor,\qquad
            w_*=\exp[-C s^2/(\beta m)].
\]
For each mask with target parity \(001,010,100\), compare the true \(X_Q\mid P,D\) with **any** probability kernel \(r_P\) using the earlier pins alone. The true-pins mean losses in SEED2 §2 satisfy
\[
 \boxed{\begin{split}
  c_{\rm TV}&\ge w_*/2,\\
  c_{\rm KL}&\ge \log 2-h_{\rm bin}((1-w_*)/2),\\
  c_{1-F}&\ge 1-\frac{\sqrt{1+w_*}+\sqrt{1-w_*}}{2}.
 \end{split}}                                                       \tag{1}
\]
Here \(h_{\rm bin}\) is binary entropy in nats. In particular when \(s=o(\beta^{5/9})\) the three lower limits are at least \(1/2,\log 2,1-1/\sqrt2\), respectively. This rules out each of the three small-error tests of SEED2 §2 in that range, including their eight-type averages. It does not rule out the physical-size test at larger s.

## Labels

**Conjectured** pending independent review. **Source-claims** for the earlier point estimates and R334. The PI supplied the center symmetry argument for distinct pinned components, checked the detour under the actual pins and emphasized the comparison with arbitrary trials. An author-side reader suggested the binary mean test. Paper only.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in R334-path-moment SEED2-slab SEED4-first-mask SEED51-prediction SEED57b-pairs SEED60-rotation SEED69-common-frame SEED71-actual-pins
do
    git show 362a79ca2:"$N/YM-$f.md" | grep -n '^###'
done
~~~

### 1. The measured sign and its two laws

Use coordinates \((t,x_1,x_2,x_3)\) on periods \(4s,8s,8s,8s\). Translate Q to anchors \([0,s-1]^4\) and take j to be the unique active spatial index of its **original** parity. In this note m denotes the smaller square length, distinct from SEED71's boundary index. Let X be the straight transport from 0 to \(s e_j\), including the last outward lead. This is the long contact path in SEED71 §4.

A second path from 0 to \(s e_j\) uses only P,D. In the \((t,x_j)\) plane with other coordinates zero use vertices
\[
       (0,0),\ (0,-s-1),\ (2s,-s-1),\ (2s,2s),\
                                  (0,2s),\ (0,s)
\]
and straight runs. Write Y for its transport. On the initial reversed spatial run the positive anchors \(-s,\ldots,-1\) are in the negative pin slab, and \(-s-1\) is in D. Both time runs at spatial offsets \(-2,+2\) are in D. The spatial run at time \(2s\) is in D throughout, including at each corner. On the last reversed run the positive anchors \(s,\ldots,2s-1\) belong to the positive pin slab. These checks use the actual circular distance in the four-cell time direction. The path and X form a rectangle, up to base shift and reversal.

The two slabs have disjoint vertex sets. The site gauge equal to \(-1\) on all vertices incident to the positive slab and \(+1\) elsewhere fixes P. It negates both X and Y, since their initial vertex belongs to the negative slab and their terminal vertex belongs to the positive one. In particular \(Y\mid P\) is centrally symmetric under the actual law. In the comparison law \(P_{P,D}r_P\), X and Y are independent given P, so \(E_{\rm trial}(X\cdot Y)=0\), even for a trial with nonzero conditional mean of X.

Apply the same random binary observation to both laws, with probability \((1+X\cdot Y)/2\) of a positive value, using the Euclidean dot product on unit quaternions. The trial coin is fair. The true coin has mean sign
\[
         E(X\cdot Y)=W(3s+1,2s),                                  \tag{2}
\]
where \(W(a,b)\) denotes the mean real quaternion part of the j-by-time rectangular holonomy on this same torus. The three mean costs are exactly the corresponding divergences of the joint laws because their P,D marginal is common. By data processing and the elementary binary formulas, (1) follows once \(W(3s+1,2s)\ge w_*\). In particular the KL bound applies to \(I(X_Q;D\mid P)\) by choosing the true marginal kernel given P.

### 2. A perimeter bound on the intermediate square

On the \(m\)-by-\(m\) square in the time and j directions based at the origin use the common time-first frame of SEED69. Let h be its oriented face indicator with one common sign. I claim
\[
                    1-W(m,m)\le C m/\beta .                       \tag{3}
\]
Use \(L=\lfloor\beta^{1/12}\rfloor^2\), \(\delta=\beta^{-1/2}\), scaled imaginary framed faces \(F_i(f)\), and point cochains \(v_f^L\) of SEED61 (2). For any one basis color i set
\[
      a=\sum_f h(f)v_f^L,\qquad
      F_i(h)=Z_{a,i}+\sum_f h(f)V_i^L(f).
\]
The point residuals are defined with the same origin for **all** faces. The proof of SEED69 (1) at order two applies uniformly to these offsets. Its initial scale is comparable to J and the offset is only \(O(J^{1/3})\). Thus the whole recursion fits inside the lift and the return to L has the same cochain tail norm. By the triangle inequality,
\[
               \left\|\sum_f h(f)V_i^L(f)\right\|_2
                                 \le C m^2/\sqrt J\le C\sqrt m.    \tag{4}
\]

For the parallel score we keep its actual signed cochain. Write \(\Pi=d_1d_1^* A_4^{-1}\). The inverse fourth-power tail of the point curl plus its cutoff commutator gives
\[
   \|d_1 a-\Pi h\|_{\ell^2}\le C m^2/L^2,\qquad
   \|\Pi h\|_{\ell^2}^2
     =\langle d_1^* h,A_4^{-1}d_1^*h\rangle\le C m.                \tag{5}
\]
In the second pairing \(A_4^{-1}\) acts componentwise on edges by the same scalar Green function. The lattice boundary of h is four straight runs of length m. The Green function has absolute upper bound \(C(1+|x|_\infty)^{-2}\), by the dyadic shell argument of SEED51 §1 with zero numerator differences. This sums to an absolute constant from any one edge to any one such run. Summing over the boundary edges proves (5). The cutoff error in (5) is at most \(C\sqrt m\) since \(m^3\le J\le C L^2\).

By integration by parts \(E Z_{a,i}^2=E D_{a,i}^2 S\) for the unscaled Wilson price sum S. In the parallel real trace the linear imaginary insertion vanishes in the Hessian about identity. As in SEED60b (6), using SEED60 (1) at each radius for the original frame,
\[
    E Z_{a,i}^2\le \|d_1a\|_{\ell^2}^2+
            C\beta^{-1}\sum_g (1+|x_g|_\infty)
                                  \left(\sum_{e\in g}|a(e)|\right)^2
                     \le C'(m+\beta^{-1}m^5).
\]
Indeed the squared weighted sum for a single point cochain is \(O(m)\), since its center is within m and its squared inverse cube is summable with weight \(1+|x-x_f|_\infty\). Sum the weighted norms over the \(m^2\) faces before squaring. Thus \(\|F_i(h)\|_2\le C\sqrt m\), using \(m\le\beta^{1/9}\).

In the time-first frame all j edges on this plane and the initial time run at \(x_j=0\) are tree edges. Within a column at fixed time coordinate t, the positive \(0j\) faces telescope in increasing j coordinate to the inverse top time link, since the face products are \(L_0(t,x_j)L_0(t,x_j+1)^{-1}\). Taking columns in decreasing time coordinate gives the exact rectangular holonomy based at zero, up to orientation. For a product of unit quaternions the error after subtracting one and the sum of the imaginary parts is bounded by \(C(\sum_f|T_f-1|)^2\), where \(T_f\) are the factors. Expand once by telescoping and bound each prefix minus one by the sum of its chord lengths, using \(1-\operatorname{Re}T_f=|1-T_f|^2/2\). SEED4 (6) bounds each fourth norm by \(C\delta\). The rectangle chord in second norm is consequently at most
\[
                   C(\delta\sqrt m+\delta^2 m^4)
                                           \le C'\delta\sqrt m .
\]
Here \(\delta m^{7/2}\le1\). Squaring and dividing by two proves (3).

### 3. Propagate the estimate and check its scope

Use R334 §1 on the very same periodic torus. For clarity, in either chosen time direction of length n, the rectangular expectation at separation k times the partition function is a sum of nonnegative terms
\[
       e_l \lambda_l^{n-k}\lambda_h^k
                            |\langle l,B_\nu h\rangle|^2 .
\]
Here \(\lambda_l\) are eigenvalues of the positive unprojected transfer, \(e_l=0,1\) those of the commuting gauge projector, and \(B_\nu\) multiplies by a real component of the transverse path. The projector stays on the closing arc. Thus the sequence is log convex by Cauchy and equals one at separation zero after normalization. This works in each direction separately, without a symmetry interchanging unequal periods. For sufficiently large coupling (3) gives a positive value, and log convexity propagates positivity to the needed separations. Interpolating m between zero and a, and then between zero and b, gives
\[
   W(a,b)\ \ge\ W(m,b)^{a/m}\ \ge\ W(m,m)^{ab/m^2}
             \ \ge\ \exp[-C ab/(\beta m)]                         \tag{6}
\]
for integer \(a,b\ge m\) strictly below their respective periods. No divisibility is needed. The lengths \(3s+1,2s\) are below \(8s,4s\), so this proves (1).

For \(s\le\beta^{1/3}\), the exponent \(s^2/(\beta m)\) is \(O(s^{5/3}/\beta)=o(1)\). Above that range it is \(O(s^2/\beta^{10/9})\). Thus \(s=o(\beta^{5/9})\) makes the lower limits in the result follow. Even the average over the eight types pays at least three eighths of those limits, larger than each corresponding SEED2 threshold. All these are statements about the stated sufficient tests.

## Not done / not checked

**GAP:** At physical \(s=\lceil L_{\rm phys}/a\rceil\) growing faster than \(\beta^{5/9}\), (6) can give a vanishing lower bound. The calculation proves neither failure nor success of the physical tests in that regime. It is a finite-regulator obstruction under specific growth conditions, with cutoff first at fixed issued index and then the same outer returns. Failure of a sufficient criterion would not refute a mass gap.

## Resume here

Separate the joint center sign from the rest of the contact chart at the true pins. A bound for a single undecorated rectangular loop need not control a sign tested with other gauge-invariant observations.
