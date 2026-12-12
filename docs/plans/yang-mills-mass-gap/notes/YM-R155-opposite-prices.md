# YM-R155 | Opposite action correlations on one short torus

## Result

For the Wilson family a **single chosen width** \(b=4LM\) gives a sufficient test using two disjoint price marks halfway around the ordinary short torus. The test (6a) uses no partition ratios. The marks can be local prices, spatial averages, or corrected averages. The initial proposal (6) using a maximum over all widths has a fatal obstruction under YM-R153. We retain its derivation so the distinction is checkable.

A commutator calculation gives the exact infimum over a class of corrections. In the other direction the positive lower length in YM-R153 forces a nonzero cost for each passage of the relevant scale. The one-width upper bound remains open, as does the existence of any seed on the tuned trajectory.

## Labels

**conjectured** for these paper arguments. YM-R154 supplies a paper reduction using the earlier finite growth theorem. The first-passage conclusions additionally depend on the conditional YM-R153 and the stated running assumptions. No measurement, new kernel proof or assumption that a local lattice price is a normalized continuum stress trace.

## Evidence

### 1. A symmetric layer price

Fix an integer \(b\ge512\) divisible by four, spatial side \(2b\) and nonnegative bare parameter \(t\). Set \(V=(2b)^3\). Use the same coupling on time periods \(b\) (strip) and \(2b\) (cube). Let \(X_s\) be the spatial configuration at time \(s\) and \(u_s\) the time links from \(s\) to \(s+1\). At spatial site \(x\) put
\[
 e_s(x)=\frac{1}{6}\left(
   \sum_{i=1}^3 P_{0i}(x,s)
  +\frac12\sum_{1\le i<k\le3}(P_{ik}(x,s)+P_{ik}(x,s+1))\right).
\]
Here 0 labels the temporal direction and \(P\) is the normalized Wilson price in YM-R154. Write \(e_s=V^{-1}\sum_x e_s(x)\). On a full torus the action is \(6V\sum_s e_s\). Each \(e_s(x)\) is invariant under step reversal, which swaps the two endpoint slices and inverts the time links. For a mixed face this uses a cyclic permutation of the inverse inside the real trace. Translation invariance makes its expectation \(p_S\) or \(p_C\), the respective mean price per face. No equality between magnetic and electric means is required.

Let \(T\) be the positive, real symmetric transfer on spatial product probability Haar, with both spatial half weights and the time links integrated. Use the paper trace identification of YM-R149 §1, so \(Z_h=\operatorname{Tr}T^h\) for \(h\ge2\). Write \(B_x\) for the same step kernel with the multiplier \(e_s(x)\) **inside** the time-link integral. Its spatial average \(B\) satisfies
\[
                 T'=-6V B .
\]
Compactness gives bounded continuous kernels and differentiation in Hilbert–Schmidt norm on compact parameter intervals. No individual eigenvector is differentiated.

Use the width-two mark \(F_s(x)=(e_s(x)+e_{s+1}(x))/2\), with kernel \(C_x=(B_x T+T B_x)/2\). One may instead take the magnetic part entirely at the middle slice and average only the two electric parts. The two-step kernel is still symmetric and both means unchanged. The following arguments through section 3 use only these two properties and the same two-step local mark at both occurrences. They include spatial averages.

### 2. A matrix bound without a contact term

Normalize half a strip by
\[
   A=\frac{T^{b/2}}{\sqrt{Z_b}},\qquad
   L_x=\frac{T^{b/4-1}C_x T^{b/4-1}}{\sqrt{Z_b}},\qquad
   P=\operatorname{Tr}A^4=Z_{2b}/Z_b^2=e^{-K_b}.
\]
All powers in \(L_x\) are integers. In the real Hilbert space of Hilbert–Schmidt operators one has
\[
 \|A\|^2=1,\quad
 \langle A,L_x\rangle=p_S,\qquad
 \langle A^3/P,L_x\rangle=p_C,\qquad
 \langle L_x,L_y\rangle=\mathbb E_S[F_0(x)F_{b/2}(y)].               \tag{1}
\]
Indeed \(L_x\) has total width \(b/2\). The last product closes two such halves. Cyclicity leaves \(b/2-2\) blank steps between the marked intervals in either direction. Pairing with \(A^3\) closes width \(2b\), initially divided by \(Z_b^2\), hence division by \(P\). All products have Hilbert–Schmidt trace pairings with the original step weights. These are normalized expectations of actual periodic marks.

Let \(W=A^3/P-A\). It is orthogonal to \(A\). With \(\pi_i=\lambda_i^b/Z_b\) from the eigenvalues of \(T\),
\[
 \|W\|^2=\frac{Z_bZ_{3b}}{Z_{2b}^2}-1
         =\frac{\sum_i\pi_i^3}{(\sum_i\pi_i^2)^2}-1
         \le e^{K_b/2}-1 .                                            \tag{2}
\]
The last inequality follows from \(\max_i\pi_i\le\sqrt{\sum_i\pi_i^2}\). This uses the same purity geometry as YM-R135. The appearance of \(Z_{3b}\) in the identity does not require a third observation in the bound.

The centered vectors \(L_x-p_S A\) have Gram matrix
\(Q_{xy}=\operatorname{Cov}_S(F_0(x),F_{b/2}(y))\). Their pairings with \(W\) are \(p_C-p_S\). Testing any real linear combination gives the matrix inequality
\[
        (p_C-p_S)^2\,\mathbf1\mathbf1^{\mathsf T}
             \ \preceq\ (e^{K_b/2}-1)Q .                              \tag{3}
\]
This includes \(K_b=0\) without division. No pointwise sign for the off-diagonal entries follows. In particular \(Q_{xx}\) and \(V^{-2}\sum_{x,y} Q_{xy}\) are nonnegative. The second is at most the first by convexity of squared norm and translation invariance. More generally for any real symmetric two-step mark with those means, put
\[
       C_b(t)=\operatorname{Cov}_S(F_0,F_{b/2})\ge0 .
\]
The scalar form of (3) holds with \(C_b\). It also follows by splitting both moment traces in a transfer eigenbasis and dropping the nonnegative off-diagonal squares in the opposite-mark variance.

### 3. The maximum test and its obstruction

Let \(c=1699/100,\ d_-=e^{-2}/c,\ d_+=e^{-1}/c\), and define
\[
 \Psi(x)=\arccos(e^{-x/4}),\qquad
 \Delta=\Psi(d_+)-\Psi(d_-)>0.
\]
For \(x>0\), \(\Psi'(x)=1/(4\sqrt{e^{x/2}-1})\). In the open band \(d_-<K_b<d_+\), (3) and YM-R154 (1) give
\[
 \left|\frac{d}{dt}\Psi(K_b(t))\right|\le24b^4\sqrt{C_b(t)}.            \tag{4}
\]
This change of variable cancels the purity factor exactly in the bound.

Now specialize to dyadic widths. Replace the clipped function of YM-R154 by one equal to zero below the band, \(\log 2\) above, and
\((\log2)(\Psi(x)-\Psi(d_-))/\Delta\) inside. Its finite dyadic sum differs from \(I_J\) by at most \(\log2\), since only one term can be intermediate. It starts at zero. Applying (4) almost everywhere and integrating gives
\[
 I_J(\beta)\le\log2+
 \frac{24\log2}{\Delta}\int_0^\beta
       \max_{9\le j\le J} 2^{4j}\sqrt{C_{2^j}(t)}\,dt.                 \tag{5}
\]
There is no derivative singularity at vanishing \(K_b\) for the clipped function. For different \(t,b\) one can choose different marks satisfying (3) provided the resulting bound is measurable. The derivative in (4) is of the original unmarked cost.

Thus for \(J=\max(9,\lceil2\log_2 M\rceil)\) it would suffice, on the frequent native pairs in the sense of YM-R154, to show
\[
 \boxed{\quad \int_0^{\beta(N,p)}
   \max_{9\le j\le J} 2^{4j}\sqrt{C_{2^j}(t)}\,dt
       \le \frac{\Delta}{24\log2}\log M + O(1).\quad}                 \tag{6}
\]
The additive constant must be uniform on the hits. The sufficient condition has a conditional obstruction. Assuming the source identifications and premises of YM-R153 together with the transfer bounds (2)–(4), **(6) fails on frequent pairs**. Here is the argument.

Replace \(d_+,d_-\) by \(x=e^{-u}/c,\ y=e^{-2u}/c\) for \(1\le u\le\log 4\). The growth theorem still gives at most one active dyadic width because \(cy=(cx)^2\) and \(x<1/17\). The new clipped sum is at least \(\log M-O(1)\) by YM-R153, since every level up to \(\eta M\) is full. Integrating its derivative forces the *same left side* of (6) to be at least
\[
 \frac{\Delta(u)}{24\log2}\log M-O(1),\qquad
 \Delta(u)=\Psi(x)-\Psi(y).
\]
But
\[
 4\Delta'(u)=\frac{2y}{\sqrt{e^{y/2}-1}}-\frac{x}{\sqrt{e^{x/2}-1}}>0 .
\]
Indeed \(2\sqrt{y/x}\ge1\), while \(z/(e^{z/2}-1)\) is strictly decreasing for \(z>0\) by strict convexity of the exponential. Thus \(\Delta(\log4)>\Delta(1)=\Delta\), contradicting (6) on any frequent set. This uses the same choices of the price bounds independently of the proof's clipping function, including the pointwise optimized values of section 4. It also explains why dropping the active-scale condition can destroy a seemingly well-normalized target.

The maximum can instead be restricted to the unique active width for the original band, with zero contribution if there is none. The corresponding upper condition is still sufficient by (4). This proof of impossibility does not apply to that integral, which now uses the cost to select a width.

For a bound local to each passage use the last lower hit \(s_j\) before the first upper hit \(T_j\) of YM-R154 §3. Then
\[
 \int_{s_j}^{T_j} b_j^4\sqrt{C_{b_j}}\,dt\ge\Delta/24,\qquad
 \int_{s_j}^{T_j} b_j^8 C_{b_j}\,dt\ge
                 \frac{\Delta^2}{576(T_j-s_j)}.                        \tag{7}
\]
These intervals have disjoint interiors. For the fraction of levels in YM-R154 (6) with \(T_j-T_{j-1}\le(1+\epsilon)a\log2\), the supremum of \(b_j^8 C_{b_j}\) on the open interval is at least \([\Delta/(24(1+\epsilon)a\log2)]^2\). Here \(a\) is the logarithmic running coefficient. Neither the first passage nor the maximizing parameter need be a sampled physical coupling.

### 3a. A one-width test

There is a different sufficient test involving **no** selection by a partition cost. The derivative bound (4) holds wherever \(K_b>0\), without the active restriction. For clarity at zero apply it first to \(\Psi(K_b+\varepsilon)\), \(\varepsilon>0\). Its derivative in absolute value is bounded by \(24b^4\sqrt{C_b}\) everywhere, since (3) controls \(D_b\) and the denominator increases. Integrate from \(0\) to \(\beta\), using \(K_b(0)=0\), and let \(\varepsilon\downarrow0\). Thus require a **single** positive integer \(L\) such that on frequent pairs, with \(b=4LM\) and eventually \(b\ge512\), the following holds
\[
   \boxed{\qquad
   b^4\int_0^{\beta(N,p)}\sqrt{C_b(t)}\,dt
                \le\frac{\Psi(1/17)}{24} .\qquad}                    \tag{6a}
\]
It gives \(K_b(\beta)\le1/17\) by strict monotonicity of \(\Psi\). The factor four ensures that both half-strip placements are integral. The same spatial length \(2b\) is used throughout this integral, at every intermediate \(t\). A frequent (6a) gives the second condition of YM-R154 §2 with \(B=4L\). For example (2) there gives \(K_{1700b}\le e^{-1}/c<\log(53/50)\). There is no requirement here that \(b\) range over powers of two. On the assumptions of YM-R153 a passing \(L\) must have \(4L>\eta\), since otherwise \(K_{4LM}>1/17\) on an eventual tail. An earlier large excursion can make this estimate too strong. The contradiction for the maximum in (6) does not establish that (6a) is attainable.

### 4. Canceling changes of basis with a trial function

For the rest use the spatial average \(e_s\) and the original symmetric average of two steps. For real continuous antisymmetric \(j(X,Y)=-j(Y,X)\) put
\[
 F_s^j=\tfrac12(e_s+e_{s+1})+
                 j(X_s,X_{s+1})-j(X_{s+1},X_{s+2}).
\]
Stationarity preserves both means. Reversal interchanges the two terms and changes their signs, so the whole difference is symmetric. With \(J_j(X,Y)=j(X,Y)T(X,Y)\) a skew-adjoint kernel, the marked kernel is
\[
             C^j=(BT+TB)/2 + J_jT-TJ_j .
\]
The subscript \(j\) denotes a trial function here. This is a real-space correction by an exact time difference. Every such choice is admissible in (5) and (6a). A finite collection gives an upper bound by taking the smallest opposite covariance. The covariance as a function of linear coefficients of the trials is a nonnegative quadratic polynomial, by the centered Gram representation.

There is an exact description of the infimum over all these trials. Let \(P_\lambda\) project onto the whole \(\lambda\)-eigenspace of \(T\). Then
\[
 C_b^{\rm opt}=\inf_j\operatorname{Cov}_S(F_0^j,F_{b/2}^j)
 = \frac1{Z_b}\sum_{\lambda>0}\lambda^{b-2}
       \|P_\lambda(B-p_ST)P_\lambda\|_{\rm HS}^2 .                    \tag{8}
\]
Indeed the covariance is the squared Hilbert–Schmidt norm of
\(T^{b/4-1}(C^j-p_ST^2)T^{b/4-1}/\sqrt{Z_b}\).
On each equal positive eigenvalue block the commutator vanishes and the middle operator is \(\lambda P_\lambda(B-p_ST)P_\lambda\). This gives the lower bound, including multiplicities. Null blocks make no contribution since \(b/4-1>0\). For unequal positive eigenvalues one can cancel any finite set of pairs by prescribing in a real eigenbasis
\[
       (J_j)_{il}=-\frac{(\lambda_i+\lambda_l)B_{il}}
                         {2(\lambda_l-\lambda_i)}
\]
on both orders of each pair and zero elsewhere. The kernel is skew, finite rank and continuous since eigenfunctions with positive eigenvalue have continuous representatives. Strict kernel positivity on a compact product permits division by \(T(X,Y)\) at this fixed regulator. Thus it is realized by a continuous antisymmetric \(j\). Exhaust the unequal pairs. The omitted squared entries tend to zero by Hilbert–Schmidt summability of the uncorrected centered operator. This proves (8). It gives no common height, locality or computable optimizer. As an infimum of continuous functions of \(t\) for fixed trials, \(C_b^{\rm opt}\) is upper semicontinuous and hence measurable. The scalar bound passes to this infimum pointwise.

One interpretation of (8) is a Fisher information at fixed parameter. Diagonalize the compression of \(B\) in each positive eigenspace of \(T(t)\) and freeze this basis at \(t\). For nearby \(s\) use probabilities
\[
       q_i(s)=\langle v_i,T(s)^b v_i\rangle/Z_b(s)
\]
in the frozen complete basis. For \(q_i(t)>0\) the product rule gives
\[
 \partial_s\log q_i(s)|_{s=t}=-6Vb(B_{ii}/\lambda_i-p_S).
\]
Thus \(\sum_{q_i(t)>0}q_i'(t)^2/q_i(t)=(48b^4)^2C_b^{\rm opt}\). This is an identity on the positive support. No derivative of a sorted eigenbasis is used and no regularity assertion at a change of rank is needed.

### 5. Provenance and scope

See YM-R149 §1 for the continuous kernel argument, YM-R152 §§2–3 for folding, and YM-R154 §§1–3 for the isotropic action derivative, active interval, frequency and first passages. The operator normalization is related to YM-R135, and the use of trial corrections to YM-R137. Here the trial cancels a commutator in an opposite-mark covariance. The calculations of (1)–(8) are paper derivations. No measured variance is used.

## Not done / not checked

GAP: no upper bound of the strength (6a) has been established for the required sequence. The original maximum test (6) fails under the stated hypotheses. Positive transfer alone gives a sign for the connected reading at the reflected separation. A bound independent of volume on the unscaled covariance is useless after multiplication by \(b^8\). A finite list of fitted trial functions cannot certify the needed uniform estimate. The criterion is sufficient for a frequency statement in a specified order, with all additional assumptions of a physical attachment still required for the corresponding band.

## Resume here

Use finite-range trial functions first and keep the unfitted constant trial as a control. Seek an analytic upper bound for the spatially averaged and corrected price under the short periodic law. Use (6a) at one chosen width, or retain the active scale. The failure of the maximum condition leaves the signed test of YM-R154 open.
