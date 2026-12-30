# YM-SEED71qvzxpl. The information density of one ordinary Wilson slice

## Result

Let t be the positive SU(2) Wilson coupling with face price \(c(U)=1-\operatorname{Re}U\) in unit quaternions. Use the ordinary Haar-projected transfer T with the spatial magnetic weights split in half. Take the cubic spatial torus of side \(2m\) with \(V=(2m)^3\) sites and \(\log m\asymp t\to\infty\). Let
\[
  U=T/\|T\|,\qquad M_k=\operatorname{Tr}U^k,\qquad
  \rho_k(x)=U^k(x,x)/M_k,\qquad
  S(x)=\sum_{\text{spatial faces}}c(x_f).
\]
The slice density is relative to **probability Haar on every raw spatial link**. Put
\(D(p)=4\sum_{j=1}^3\sin^2(p_j/2)\) and use normalized integration on the spatial Brillouin torus. Define
\[
 \begin{split}
       a_* &= 2\log(2\pi^2)-3\log(2\pi e)
                             +\tfrac32\int\log(D(p)+4)\,dp,\\
       b_* &= 3\int\sqrt{D(p)/(D(p)+4)}\,dp.
 \end{split}
\]
For integers \(k\ge h=\lceil t^{1/200}\rceil\), \(X\sim\rho_k\), each fixed \(\epsilon>0\) and all large t,
\[
 \Pr\!\left(\left|V^{-1}\log\rho_k(X)-3\log t-a_*\right|
            +\left|V^{-1}tS(X)-b_*\right|>\epsilon\right)
                              \le C_\epsilon e^{-c_\epsilon V}.     \tag{1}
\]
The conclusion is uniform in k. In (1), at \(k=m,2m\) the log density inside the probability can also be evaluated at period \(m+1\), with X still drawn at k. The calculation keeps the time holonomy and removes the spatial tree coordinates with their determinant. The bare four-dimensional action is used throughout.

**Conjectured** paper estimate. **Source-claims** for the usual trace and the ordinary normalized face comparison PE (5), including the simultaneous half-price estimate OS (1). This argument also proves the \(M_h=e^{o(V)}\) input directly rather than requiring the more precise OL estimate. PC uses linearization in pinned boxes. Here the boxes have free spatial boundaries and periodic time. The result controls information per site. An error \(o(V)\) in the log is much too large to bound the physical excited count.

**Evidence.**

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
git ls-tree -r --name-only 3c3a0a9a8 "$N" | grep -E 'SEED71qvzx(ol|os|pc|pe|pk)-|R552ch-wilson'
~~~

## 1. A spatial decomposition at short time

Let \(L=\lceil t^{1/100}\rceil\). Split each spatial axis into intervals of lengths between L and \(2L\). Consider first time \(n=h,2h\). Drop all plaquettes containing a spatial bond between different boxes. There are at most \(C nV/L\) such faces, including the spatial wraps. Write \(Z_n^\circ\) for this integral. Every dropped bond now has independent probability Haar, and the boxes are independent rectangular spatial graphs with their full internal plaquettes and periodic time. By PE (5),
\[
            1\le Z_n^\circ/Z_n\le J(t)^{-C nV/L}=e^{o(V)}.         \tag{2}
\]
Also the true normalized probability is dominated by \(e^{o(V)}\) times the normalized product law, because every dropped factor was at most one. This domination passes to a slice. The comparison is on the original periodic torus. No normalized monotonicity assertion on a free box is needed.

Consider one spatial box of side lengths \(L_i\in[L,2L]\) with v vertices, e edges and \(r=e-v+1\) spatial chords. On each time slice use the same coordinate tree (decrease the first available coordinate towards the origin). Set all spatial tree links to one. Residual rotations constant on each spatial slice put the temporal links at the root to one except for a single wrap link u with Haar measure. These choices are realized by Haar translations conditional on the original spanning-tree variables. The original product measure on the remaining coordinates is Haar, with u included. The initial root frame can be held fixed.

Write spatial links as \(\exp(X_s/\sqrt t)\) with \(X_s=0\) on the tree. Use temporal links \(\exp(A_s(x)/\sqrt t) u_s\), where \(u_s=1\) except for the last step \(u_{n-1}=u\), and \(A_s\) vanishes at the root. Use shortest logarithms. Each nonfixed Lie algebra variable has Lebesgue density
\[
        (2\pi^2)^{-1}t^{-3/2}
             \left(\frac{\sin(|z|/\sqrt t)}{|z|/\sqrt t}\right)^2
               1_{\{|z|\le\pi\sqrt t\}}.
\]
The root rotation fixing the temporal tree at the initial slice is the identity. A slice density in the chord arrays at that slice therefore lifts to the same raw density by pulling back under spatial tree fixing. The original site-frame variables are independent Haar in this representation.

Put \(E=t\sum c(U_f)\) in the box. For \(d_0,d_1\) the oriented spatial vertex and edge coboundaries, \(R_s=\operatorname{Ad}_{u_s}\), the quadratic energy is
\[
 E_0=\tfrac12\sum_s\big(\|d_1 X_s\|^2+
                       \|X_s+d_0 A_s-R_s X_{s+1}\|^2\big).         \tag{3}
\]
Indeed the electric product along a bond \(x\to y\) is the product of the exponentials with inputs \(X_s(x,y), A_s(y), -R_s X_{s+1}(x,y), -A_s(x)\) divided by \(\sqrt t\). The expression also holds for the wrap without linearizing u.

## 2. Uniform errors, including a bound for exceptional slice densities

For either energy there is a deterministic estimate
\[
                 \max(|X_s(e)|,|A_s(x)|)\le C L^2\sqrt{E}
             \quad\text{or}\quad C L^2\sqrt{E_0}.                 \tag{4}
\]
Each spatial chord is a tree loop with \(O(L)\) steps in the box. Sorting the steps by coordinate swaps and cancelling inverse steps compares it to the identity with at most \(CL^2\) plaquette chords. For the linear estimate sum the oriented differences instead. Temporal deviations are bounded using the electric faces on the tree path to the root, where both spatial links are fixed. This uses at most \(CL\) terms. For compact coordinates the length of the shortest logarithm is at most \(\pi/2\) times the chord. In particular (3) is positive definite at fixed u.

Use a common coordinate region of maximum norm \(B=L^4\log t\). On this region the log Jacobian error relative to its value at zero is \(O(L^4 B^2/t)\), and the energy error is \(O(L^4 B^3/\sqrt t)\) by third-order Taylor with bounded derivatives and bounded incidence. Both tend to zero. On the complement either energy, as appropriate, is at least \(c L^4\log^2 t\) by (4). For the compact integral the contribution is bounded by \(\exp(-c L^4\log^2 t)\) even as an unnormalized **density at any fixed slice** by integrating the other Haar variables. The full normalizer at fixed u is at least \(\exp(-C L^4\log t)\) by restricting every scaled variable to the unit ball. For the Gaussian integral on Euclidean space keep the constant Haar factors. The half-energy integral has log at most \(C L^4\log t\) by (4) and the dimension bound \(C L^4\). The same lower bound on the full normalizer holds by the unit-ball test. Thus its relative tail is also at most \(\exp(-c' L^4\log^2 t)\).

It follows that the Gaussian and Wilson normalizers at each u differ by a factor \(e^{o(1)}\) uniformly. On the coordinate region the same pointwise comparison holds for the full weights with the constant Haar factors. To bound a normalized slice density above, integrate the unrestricted Gaussian on the other variables, divide by the actual slice Haar Jacobian on that region, and add \(e^{-c' L^4\log^2 t}\) everywhere for the exceptional density. Only a one-sided comparison is needed.

## 3. Temporal twist and the transverse Gaussian

For one color let \(G\) be \(d_0\) with the root column omitted, \(\tau=\det G^\top G\), and \(\Pi\) the orthogonal projection onto the edge space \(\ker G^\top\). The transformation from tree-fixed chord coordinates to \(Y=\Pi X\) has absolute determinant \(\tau^{-1/2}\). Indeed the full map \((a,X_{\rm chord})\mapsto Ga+X\) has determinant of magnitude one, by its reduced tree incidence block. In the orthogonal decomposition into gradients and their complement the first block now has volume factor \(\sqrt\tau\). This accounts for one factor \(\tau^{-3/2}\) per time in the three-color transformation from X to Y. Conversely \(dX_{\rm chord}=\tau^{3/2}dY\) for three colors.

Integrating the temporal variables in (3) gives a constant per step, independent of u, and energy
\[
          \tfrac12\sum_s\left(\|d_1Y_s\|^2+
                                    \|Y_s-R_sY_{s+1}\|^2\right).
\]
For the spatial spectrum, let \(p_i=\pi j_i/L_i,\ 0\le j_i<L_i\), \(\lambda_p=D(p)\), \(l_p=\#\{i:j_i>0\}\). On the edge complement there are \(l_p-1\) copies for each \(p\ne0\). Indeed on each path of \(L_i\) sites the orthonormal vertex modes are cosines at half-integer positions and their normalized gradients for nonzero j give the edge modes. Their squared singular values are \(4\sin^2(p_i/2)\). Tensoring the bases, a mode p has one edge component for each positive \(j_i\). Gradient is multiplication by the vector of singular values, curl is exterior multiplication by that vector with compatible orientations. On the perpendicular subspace the squared curl equals \(\lambda_p I\). This proves the multiplicities as well as
\[
              \tau=v^{-1}\prod_{p\ne0}\lambda_p,
\]
since the full vertex Laplacian has constant unit null vector \(v^{-1/2}\mathbf1\), and its principal cofactor is obtained by projecting onto that null vector.

Write \(\omega_p=2\operatorname{asinh}(\sqrt{\lambda_p}/2)\). For any one of the three complex phases \(e^{i\phi}\) of \(\operatorname{Ad}_u\), the time matrix at this mode has determinant and diagonal inverse
\[
       2(\cosh(n\omega_p)-\cos\phi),\qquad
       v_{p,\phi}=
          \frac{\sinh(n\omega_p)}
               {2\sinh\omega_p\,(\cosh(n\omega_p)-\cos\phi)} .
\]
These follow by taking the product over frequencies \((2\pi j+\phi)/n\) of \(2\cosh\omega_p-2\cos((2\pi j+\phi)/n)\), then differentiating its log in \(\lambda_p\) and dividing by n. The twisted Fourier vectors have constant modulus. Complexification counts real multiplicities, including both conjugate phases.

In particular \(v_{p,\phi}\le v_{p,0}=\coth(n\omega_p/2)/\sqrt{\lambda_p(\lambda_p+4)}\). The determinant ratio against zero twist and the inverse ratio of variances are at most \(\coth^2(n\omega_p/2)\). Uniformly in the boxes,
\[
          \sum_{p\ne0}\log\coth(n\omega_p/2)=O(v/n^3)=o(v).       \tag{5}
\]
For \(|p|\le1/n\), dyadic shells of outer radii \(2^{-j}/n\) contain at most \(C v(2^{-j}/n)^3\) nonzero labels and the summand is \(O(1+j)\) on the shell. For larger p, \(\omega_p\ge c|p|\) gives exponential decay on shells of increasing radii. This proves (5).

The untwisted Gaussian integral has log equal to n times a box-dependent constant, independent of n, plus \(O(v/n^3)\). In fact the only factors not already powers per step are the determinants above, and their logs at zero twist are \(n\omega_p+2\log(1-e^{-n\omega_p})\). The last sum is bounded as in (5). The Gaussian integral at any u is within \(e^{O(v/n^3)}\) of that value. Thus (2) and §2 at \(n=h,2h\) imply
\[
               0\le \log M_h\le 2\log Z_h-\log Z_{2h}
                        =O(V/h^3+h V\log t/L)=o(V).               \tag{6}
\]
Here \(M_{2h}\le M_h\), and the per-box \(o(1)\) errors are absorbed since \(v/h^3\to\infty\). This is the only thermal count estimate used below.

## 4. An upper reference for the slice

Take the untwisted Gaussian at \(n=h\) on one slice and condition its chord coordinates to have maximum norm at most B. This discards at most the tail estimated in §2. Map back to compact links using the same scaled exponential and restore the independent tree frames. Call the density on raw box links \(q_G\). The full Gaussian slice density at any u, restricted to these coordinates, is at most \(e^{O(v/h^3)}\) times its untwisted version. Indeed its covariance is smaller in matrix order, and the density ratio at the origin costs at most this factor by (5). Conditioning the reference on the coordinate region only increases its density there.

Mix \(q_G\) with uniform Haar of weight \(\theta=\exp(-c_0 L^4\log^2 t)\), where \(c_0>0\) is sufficiently small. The uniform exceptional-density bound of §2 and the preceding comparison bound the true free-box slice density by \(e^{O(v/h^3)+o(1)}\) times this mixture. The two terms of the comparison can be bounded separately by the corresponding terms of the mixture. Let q be the product of the mixtures across boxes and independent Haar on the bonds between boxes. By (2), (6), and diagonal order \(U^k(x,x)\le U^h(x,x)\) for \(k\ge h\),
\[
                                \rho_k\le e^{o(V)} q.             \tag{7}
\]
For diagonal order one can sandwich the difference of the intervening powers by the continuous rows of U. The order also follows immediately by the spectral expansion on the diagonal. All estimates concern densities almost everywhere.

Two consequences will be used. An event having q-probability \(e^{-cV}\) has \(\rho_k\)-probability at most \(e^{-cV+o(V)}\). And, under \(\rho_k\), the event \(\log\rho_k<\log q-\epsilon V\) has probability at most \(e^{-\epsilon V}\) just by integration. Thus (7) controls both sides of the log comparison on the actual law.

## 5. Information and magnetic energy on that reference

Let I mark the boxes sampled from the Haar component of the mixture. Denote the conditional product density by \(q_I\), with probability \(\pi_I\) for that choice. Its distribution is used only on the reference side. Except with probability \(e^{-cV}\), I occupies at most a fraction \(L^{-1/2}\) of the vertices, by a union bound over subsets using the size of \(\theta\). The number of all possible subsets is \(e^{O(V/L^3)}\). For each fixed \(\epsilon>0\) the probability of choosing I with \(\pi_I<e^{-\epsilon V}\) is exponentially small. Also \(q\ge\pi_I q_I\) and under each \(q_I\), \(\Pr(q>e^{\epsilon V} q_I)\le e^{-\epsilon V}\). Thus we may evaluate the log on \(q_I\) with an arbitrarily small fixed tolerance per vertex and exponentially small error.

For a Gaussian box let p range over its transverse spatial modes, including \(l_p-1\) multiplicity, and let \(\sigma_p^2=v_{p,0}\) at time h. Against the original normalized slice Haar the log density on that box is
\[
 \begin{split}
     &\frac{3r}{2}\log t+r\log(2\pi^2)-\frac32\log\tau
       -\frac32\sum_{p\ {\rm transverse}}\log(2\pi\sigma_p^2)
       -\frac12\sum_{p,c} Z_{p,c}^2 +o(1),                       \tag{8}\\
     &t S_{\rm internal}=\tfrac12\sum_{p,c}
                    \lambda_p\sigma_p^2 Z_{p,c}^2+o(1).
 \end{split}
\]
Here \(Z_{p,c}\) are real standard normals before restricting to the coordinate region, with c ranging over three colors. The log Jacobian for the linear maps has the negative sign for \(\log\tau\) from §3. There are r Haar chord factors. The remaining changes in (8) are the uniformly small log Jacobian errors of §2 and a negligible normalizing log for the coordinate truncation. The magnetic action estimate is uniform on the same region.

The coefficients \(\lambda_p\sigma_p^2\) are bounded by an absolute constant using \(\coth y\le1+1/y\) and \(\omega_p\ge c\sqrt{\lambda_p}\). Thus replacing each \(Z_{p,c}^2\) by one in the totals over all Gaussian boxes costs at most \(\epsilon V\) except with probability \(C_\epsilon e^{-c_\epsilon V}\). This follows by the normal-square moment generating function, with its centered log bounded by \(C s^2\) for small absolute s. Conditioning all the boxes on the coordinate regions costs a factor \(e^{o(V)}\) by §2. The estimates hold uniformly over choices of I.

For the deterministic terms in (8), per spatial vertex the transverse mode sum tends to twice the integral over \([0,\pi]^3\) with normalized measure, equivalent to twice the stated torus integral by symmetry. The vertex mode sum tends to one copy of the integral. Indeed the missing boundary frequencies are negligible, the coth term in the log is bounded by (5), and the singular \(\log\lambda_p\) is integrable with uniformly negligible small-frequency tail by the same shell count. The bounded magnetic coefficient tends away from zero frequency to \(\sqrt{D/(D+4)}\). Finally \(r=2v+O(L^2)\), so even the \(\log t\) boundary error divided by v is \(o(1)\). Substituting in the first line, the contribution \(-\tfrac32\int\log D\) from the tree determinant cancels \(+\tfrac32\int\log D\) from the variance. The resulting limits, subtracting \(3\log t\) in the first line, are \(a_*,b_*\).

The missing deterministic terms from boxes in I cost \(O(L^{-1/2}V\log t)=o(V)\) on the typical choices. We have now proved concentration of \(\log q\) around \(V(3\log t+a_*)\), and of the internal magnetic price sum **excluding** a set of boxes of total volume at most \(L^{-1/2}V\) around \(V b_*\) after scaling. For the second assertion the event on raw fields only says that there exists such an omitted set. By (7) the two assertions transfer to \(\rho_k\) with exponential tails. No Haar assumption on the physical fields in the omitted boxes is made.

To restore the omitted magnetic price, apply OS (1) under the actual k-ring law for each possible set of omitted boxes together with all crossing spatial faces. The number of these faces is \(O((L^{-1/2}+L^{-1})V)\). The probability that their scaled sum exceeds \(\epsilon V\) is at most \(\exp(-\epsilon V/2+o(V))\), even after the union over sets. This proves (1). The \(o(1)\) statements in this proof concern deterministic errors per site or per box as specified. All exponential deviation estimates are for a fixed positive tolerance, chosen before taking the limits.

The assertions also hold in mean. Indeed the raw density has \(|\log\rho_k|\le CtV\) from the incident-face oscillation bound and normalization. The scaled magnetic price is at most \(6t V\). Thus exceptional sets of exponentially small probability are harmless. In particular the mean log density, or relative entropy against raw product Haar, has the finite part \(a_*\) in (1).

## 6. A common evaluation period

The same reference q serves both k and \(m+1\). For \(k=2m\), (6) and diagonal order give
\(\rho_{2m}\le e^{o(V)}\rho_{m+1}\).
For \(k=m\), put \(D_j(x)=U^j(x,x)\). By spectral log convexity,
\[
               D_{m+1}/D_m\ge(D_m/D_h)^{1/(m-h)} .
\]
Under \(\rho_m\), \(E[D_h/D_m]=M_h/M_m\le e^{o(V)}\). Hence except with probability \(e^{-V+o(V)}\) the right side in the last display is at least \(e^{-V/(m-h)}\). In both cases we have \(\rho_{m+1}\ge e^{-o(V)}\rho_k\) outside the stated exception. The upper bound \(\rho_{m+1}\le e^{o(V)}q\) and §4 supply the other side on a set of exponentially high probability. This proves the cross-period assertion.

The same logarithmic statement is valid in raw **tree coordinates** when the density is relative to product probability Haar on the chords. For any deterministic spatial tree, gauge invariance makes the raw density a function of the tree-fixed chords. Conditional on the tree links the remaining Haar coordinates are translated separately, hence the density of the chords is this very function. No additional site volume or choice of normalization enters.

## 7. A shrinking tolerance with finite-box centers

For an application to growing lags, put \(d=t^{-1/500}\). Define \(A_t,B_t\) as the **total** deterministic log and magnetic centers from (8), summed over all the boxes, with every squared normal set to one and the \(o(1)\)'s omitted. Do not replace these centers by limiting integrals in the following statement. There is an absolute C such that
\[
  \Pr_{\rho_k}\{\,|\log \rho_k(X)-A_t|+|tS(X)-B_t|>C dV\,\}
                              \le C e^{-c d^2 V} .                \tag{9}
\]
This holds uniformly for \(k\ge h\). With \(k=m,2m\) it holds also with the log evaluated at \(m+b\) for integers \(1\le b\le m/2\), separately for each b.

Indeed the log loss in (7) is \(O(V[h^{-3}+h\log t/L])=o(d^2V)\), by (2), (5), (6) and the per-box errors bounded by one. The box count is \(O(V/L^3)=o(d^2 V)\). The mixture omission tolerance in §5 costs \(O(V L^{-1/2}\log t)=o(dV)\) in the deterministic centers and \(O(V L^{-1/2})=o(dV)\) faces. The same likelihood bounds apply at tolerance dV with exceptional probabilities \(\exp(-c dV)\) after the union over sets. The Gaussian-square bound at that tolerance costs \(\exp(-c d^2 V)\) by using a tilt proportional to d. These estimates prove (9). In §6 compare \(D_{m+b}\) to \(D_m\) with exponent \(b/(m-h)\le1\) eventually, on the event \(D_h/D_m\le e^{d V}\). The exceptional probability is at most \(\exp(-dV+o(d^2 V))\). For \(k=2m\) diagonal order still applies. Thus the cross-period bound has the same scale.
