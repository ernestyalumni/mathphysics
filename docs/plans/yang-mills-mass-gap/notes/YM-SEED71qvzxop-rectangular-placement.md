# YM-SEED71qvzxop. Placement and injectivity on logarithmically rectangular Wilson tori

## Result and scope

Use the ordinary periodic four-dimensional SU(2) Wilson law with probability Haar on each link, elementary price \(1-\operatorname{Re}U_f\) in unit quaternions and coupling \(t\). Put
\[
 L=\log t,\qquad \lambda=t^{-1/2},\qquad
 t^\alpha L^{-U_*}\le A\le t^\alpha L^{U_*},\qquad d=A^{-1},\qquad
 A L^{-M}\le N_i\le A,\quad W=\prod_i N_i .
\]
Here \(\alpha>0,\ U_*,M\ge0\) are fixed, and the \(N_i\) are integers. The range for A allows multiplication by any fixed log power, enlarging \(U_*\) if necessary. A subscript L allows fixed powers of L. We use counting norms. At a positive link \(e=(x,i)\), write \((d_0 k)_e=k_x-k_{x+i}\). Write \(d_1\) for the exterior difference on links and \(d_1^*\) for its adjoint on antisymmetric faces. Let \(\mathscr V\) be the imaginary quaternion link arrays with \(d_0^*v=0\) and zero mean in each direction. Let \(\mathcal C\) be the cone of collinear four-tuples of imaginary quaternions, including zero.

After any of the sixteen choices of center signs across the four wrapping seams, use the chart
\[
 U^\sigma_{x,i}=g_x e^{v_{x,i}}e^{a_i}g_{x+i}^{-1},\qquad
 g_0=1,\qquad v\in\mathscr V .
\]
A frequency band \(I=[q,s)\) is cut in \(\rho_\infty(p)=\max_i |1-e^{\mathrm i p_i}|\). Write \(P_I\) for that orthogonal projection. Take a partition from d to 8 with boundedly many bands and
\[
                   s/q\le C\lambda^{-\Delta},\qquad \Delta=.04 .
\]
There are no nonzero frequencies below d.

**Conjectured conditional result.** Subject to the paper **Source-claims** listed below, there is a fixed \(P_0\) so that for any fixed \(P\ge P_0\) the open restrictions
\[
 \max_i N_i|a_i|<.55\pi,\qquad
 {\rm dist}(a,\mathcal C)<d\lambda^{1/4},\qquad
 \|P_Iv\|_\infty<\lambda^{.96}s L^P\quad\text{for every }I                 \tag{1}
\]
give an injective nonsingular chart in each sign. Given the reference in §1, at each such shape, outside an event of ordinary Wilson probability \(O_F(t^{-F})\) for any prescribed fixed \(F>0\), some sign gives a representation with
\[
 \begin{split}
  \max_i N_i|a_i|&\le .54\pi,\qquad
  {\rm dist}(a,\mathcal C)\le \tfrac12 d\lambda^{1/4},\\
  v&=d_1^*T+w,\qquad
  \|T\|_\infty\le C_F\lambda L,\qquad
  \|w\|_\infty\le C_F\lambda d n^3 L^{J},\\
  \|P_{[q,s)}v\|_\infty&\le \tfrac12\lambda^{.96}s L^P
                        \qquad(d\le q<s\le 8).
 \end{split}                                                        \tag{2}
\]
The last estimate holds simultaneously for all the indicated rectangular cuts. The powers J and \(P_0\) can be fixed independently of F. Constants and onset may depend on F. The probability bound is uniform in the periods and A in the stated ranges. There is no conditioning on a selected sign.

Consequently, for the full unnormalized integral Z and the integral \(Z_0\) of the Wilson weight over the identity-sign image in (1),
\[
                (1-O_F(t^{-F}))Z/16\le Z_0\le Z.                     \tag{3}
\]
The same comparison holds if one uses the inner thresholds in (2) for the angle and band restrictions, with the thresholds taken open. The argument below gives strict slack there. Intersection between different sign images is allowed.

**Evidence.** We use MA appendix (A5)–(A6) for transfer, NB (4) for the local Hodge estimate, and adapt ND §§1–5 and R375 (3)–(6). These suffixes refer to the project papers.

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
git ls-tree -r --name-only ffdfbc6ea "$N" | grep -E '/YM-(R375-|SEED71qvzx(ma-appendix|n[bd]))'
~~~

## 1. Reference hypotheses

Use the same coupling t. Fix \(0<\alpha_0<\alpha\) with \(0<\alpha-\alpha_0\le .004\). Take an integer \(D=t^{\alpha_0+o(1)}\), and put \(n=\lceil128 A/D\rceil\). One may take \(D=\lceil t^{\alpha_0}\rceil\). Thus every \(N_i\ge 4D\) eventually and \(n\le t^{.004+o(1)}\). We need two inputs at D only.

* On all periods in \([2D,4D]^4\), \(g(N)-p_\infty(t)W\le C_p L\), where g is log partition and \(p_\infty\) the limiting log partition per site.
* On \((2D)^4\) the ordinary Wilson field admits a chart among the sixteen signs, with \(D^2\chi\lesssim_L\lambda\), potential \(Y\) satisfying \(v=d_1^*Y\), and \(\|Y\|_\infty+\|v\|_\infty\le C_F\lambda L\) outside probability \(O_F(t^{-F})\). Here \(\chi=\max_{i,j}|A_i A_j-A_j A_i|\) and the reference constants \(A_i=e^{a_i}\) obey \(|A_i-1|\le C/D\).

The proof of MA (A6) uses the reference side only in the period inequalities, the pressure assumptions and the dyadic multiplicities. Hence its estimate also holds for \(D=t^{\alpha_0+o(1)}\) with the stated inputs. Use a fixed pressure constant and fixed log powers independent of the requested confidence. The proof of injectivity below needs neither input. The staggered widths allow \(n^3\lambda^{.04}\) to vanish by a power, leaving room in (1) even at the last frequency.

## 2. Actual local witnesses

Use the common coarse index \(c\in(\mathbb Z/n)^4\), spacings \(H_i=N_i/n\) and centers \(\xi_c=(H_i c_i)_i\). Let \(z_c\) be the rounded center in the compatible lift, resolving ties downward. Then
\[
                c_*D L^{-M}\le H_i\le D/128
\]
for an absolute \(c_*>0\). Around each \(z_c\) use a lifted closed D-cube. On it test the existence of site gauges \(p_c\), imaginary face arrays \(B_c\) and constant unit quaternions \(A_{c,i}\) with
\[
 \begin{split}
 p_c(x) U_{x,i}p_c(x+i)^{-1}
              &= e^{(d_1^*B_c)_{x,i}} A_{c,i}+O_L(\lambda/D),\\
 \|B_c\|_\infty&\le C_F\lambda L,\qquad |A_{c,i}-1|\le C/D,\qquad
 \max_{ij}|A_{c,i}A_{c,j}-A_{c,j}A_{c,i}|\lesssim_L\lambda/D^2 .
 \end{split}                                                        \tag{4}
\]
It suffices to require the equations away from two outer layers. Use fixed closed tolerances in (4). Compact projection gives a measurable test, gauge invariant and local to the cube. On the reference torus a wrapping sign restricts to a site change on the cube. Under reflection the oriented pullback commutes with the cellular adjoint in the interior. A reversed link has
\[
       (e^{v_e}A_i)^{-1}=e^{-\operatorname{Ad}(A_i^{-1})v_e}A_i^{-1}
                       =e^{-v_e}A_i^{-1}+O_L(\lambda/D).
\]
Thus the same test holds with arbitrary polynomial confidence at each reflected placement, using the true pullback of the face potential and the appropriate shifted bases.

Apply MA appendix (A5)–(A6). Its lower pressure bound is ordinary transfer monotonicity. Its upper bound on \([2D,4D]^4\) is the first input of §1. For reference failure \(O(t^{-16F'})\), the failure at each target cube is at most \(O(t^{16C_p-F'})\), with \(C_p\) enlarged for the fixed dimensional constants in that comparison. Choose \(F'>F+16C_p+2\) and sum over \(n^4\) placements. This supplies (4) simultaneously on the **same original field** at the required confidence. There is no assumption of independence among overlaps, nor a condition on arbitrary exterior pins.

## 3. Comparing local frames and matching the handles

All remaining placement estimates are deterministic. We give the patching argument because ND as stated assumes comparable periods and power growth of the ratio of widths.

In each lift put
\[
 Q_c(x)=\prod_i A_{c,i}^{x_i-z_{c,i}},\qquad l_c(x)=Q_c(x)p_c(x),
 \qquad u_{c,x,i}=\operatorname{Ad}(Q_c(x))(d_1^*B_c)_{x,i}
\]
in fixed coordinate order. Moving one constant past \(O(D)\) factors, also for negative runs, costs \(O_L(\lambda/D)\) by (4). Thus the peeled links are \(e^{u_c}+O_L(\lambda/D)\), and \(\|\nabla Q_c\|_\infty\le C/D\). Here and below \(\nabla\) on arrays denotes the list of first lattice differences.

For centers within four coarse steps per axis, their interior overlap has side lengths comparable to D. On any fixed fractional shrink containing the central region used below, the relative gauge \(k_x=l_c(x)l_{c'}(x)^{-1}\) satisfies
\[
                       \|\nabla k\|_\infty\lesssim_L \lambda/D .     \tag{5}
\]
Indeed \(k_x=e^{u_{c,x,i}}k_{x+i}e^{-u_{c',x,i}}+O_L(\lambda/D)\). Along the simultaneous exponential path the derivative at zero is \(V=u_{c,x,i}k_{x+i}-k_{x+i}u_{c',x,i}\). At parameter z it is \(e^{zu_{c,x,i}}V e^{-zu_{c',x,i}}\), differing from V by \(O(\lambda L)|V|\) on \([0,1]\). Hence \(|V|\le 2|k_x-k_{x+i}|+O_L(\lambda/D)\). Move the rotations and k inside \(d_1^*\) using the discrete product rule. On a larger interior box with \(X=\|\nabla k\|_\infty\) there,
\[
  d_0 k=d_1^*\widetilde B+O_L(\lambda/D+\lambda X),
                  \qquad \|\widetilde B\|_\infty\le C_F'\lambda L .
\]
For example take the difference of \((\operatorname{Ad}Q_c)B_c\) times k on the right and k times \((\operatorname{Ad}Q_{c'})B_{c'}\), evaluated at the face base. Apply NB (4) to the closed field \(d_0 k\). This local estimate costs \(C\log(2D)\) times the sum of the potential norm divided by D and the error norm. Its cutoff proof uses only the overlap geometry. Starting from \(X\le2\), use a fixed \(j>2\alpha+2\) nested shrinks so \((C\lambda L^C)^j=o(\lambda/D)\). This proves (5). The oscillation on the shrunken box is \(O_L(\lambda)\). In particular the exponential comparison charged the difference above, avoiding any unstructured error of size \(\lambda^2\).

On the cubic coarse torus define
\[
              W_{c,i}=l_c(z_c)l_{c+i}(z_c)^{-1}.
\]
Evaluate the transitions around a square instead at the first center. These evaluations all lie in the shrunken overlaps, and telescope there. By (5) each plaquette of W has chord \(O_L(\lambda)\). Multiply all wrapping bonds in any chosen axes by center signs to give the four coordinate handles \(P_i\) based at zero principal angles at most \(\pi/2\). Implement the same signs on the fine links. On each fine cube multiply the local frame by the central sign from its rounded center to x in the lift, one at the center. Along neighboring centers the ratio of these changes is precisely the coarse seam sign by the compatible lifts. The local equations and (5) are unchanged.

Put
\[
       \kappa_i=\log P_i,\qquad a_i^0=\kappa_i/N_i,\qquad
       C_i=e^{\kappa_i/n},\qquad A_i^0=e^{a_i^0}.
\]
Tiling a full handle rectangle gives commutator chord \(O_L(n^2\lambda)\). By the quaternion commutator formula, with sinc bounded below on the indicated angle range,
\[
   |\kappa_i\times\kappa_j|\lesssim_L n^2\lambda,\qquad
   A\,{\rm dist}(a^0,\mathcal C)\lesssim_L n\sqrt\lambda,\qquad
   |C_iC_j-C_jC_i|\lesssim_L\lambda .                                \tag{6}
\]
For the middle assertion project all \(\kappa_i\) onto the line of the longest one if its length is at least \(n\sqrt\lambda\), and otherwise use zero. Dividing each vector by its own \(N_i\) preserves collinearity and costs at most \(L^M/A\).

For this choice of n an elementary sorted-path construction replaces the interpolation in ND §2. For \(c_i\in\{0,\ldots,n-1\}\) take the positive runs in coordinate order from zero to c. Denote their products by \(W(c)\) and \(C(c)\) in W and the constant coarse field C. Set \(R_c=C(c)^{-1}W(c)\). Then
\[
                       |R_c W_{c,i} R_{c+i}^{-1}-C_i|
                                  \lesssim_L n^2\lambda .           \tag{7}
\]
To check this, append step i to the sorted path and reorder in both fields by adjacent swaps. Without a wrap the result is the sorted path to \(c+i\). At a wrap move all n steps in direction i to the front, preserving the relative order of the others. The result is the handle followed by the sorted path to \(c+i\) modulo n. The two handles coincide since \(C_i^n=P_i\). There are \(O(n^2)\) swaps, each charged by one plaquette chord in each field. Bi-invariance of the chord and cancellation of the common handle give (7).

## 4. Patching in the fine links

Use real, unrounded centers in
\[
   S_c(x)=\prod_i e^{-(x_i-\xi_{c,i})a_i^0},\qquad
   F_c(x)=S_c(x)R_c l_c(x).
\]
Inside \(|x_i-\xi_{c,i}|\le4H_i\), the exchange of two runs in different directions costs \(O_L(\lambda)\) by (6), since each run occupies \(O(1/n)\) of its own period. For exchanging a single step with a run the cost is \(O_L(n\lambda/\min_i N_i)=O_L(n\lambda/A)\). This uses \(|\sin x|\le |x|\) also for real run lengths. Consequently
\[
    S_{c+i}(x)=S_c(x)C_i+O_L(\lambda),\qquad
    S_c(x)S_c(x+i)^{-1}=A_i^0+O_L(n\lambda/A).
\]
Use the adjacent lift also at a wrap. From (5) and (7), for neighboring centers in the needed common region,
\[
    D_{cc'}(x)=F_c(x)F_{c'}(x)^{-1}=1+O_L(n^2\lambda),\qquad
                   \|\nabla D_{cc'}\|_\infty\lesssim_Ln^2\lambda/A .
\]
For the first assertion move the middle transition to \(z_c\) and apply (7). For the second, the outer rotations change by the same left multiplication by \((A_i^0)^{-1}\) up to \(O_L(n\lambda/A)\). Conjugating a deviation \(O_L(n^2\lambda)\) by this angle costs \(O_L(n^2\lambda/A)\) since \(|a_i^0|\le C L^M/A\). The middle transition change costs \(O_L(\lambda/D)=O_L(n\lambda/A)\). Telescope along a bounded number of adjacent centers when two tent supports meet, with two fine steps of enlargement. Every intermediate center can be chosen in the common lifted coordinate box, so the same interior estimates apply.

Let
\[
 \sigma_c(x)=\prod_i(1-|x_i-\xi_{c,i}|/H_i)_+,\qquad
 G(x)=\frac{\sum_c\sigma_c(x)F_c(x)}{|\sum_c\sigma_c(x)F_c(x)|}.
\]
The periodic tents sum to one and have bounded overlap. Their first differences cost \(O(L^M/D)\). Multiply the sum by \(F_c(x)^{-1}\) on the right before differencing. The derivatives of the weights sum to zero, and all rotations in the sum are within \(O_L(n^2\lambda)\) of identity in this frame. Thus the denominator is at least one half and on the enlarged support
\[
                  L_c=G F_c^{-1}=1+O_L(n^2\lambda),\qquad
                       \|\nabla L_c\|_\infty\lesssim_Ln^3\lambda/A .
\]
For \(e^{u_{x,i}}=G(x)U^\sigma_{x,i}G(x+i)^{-1}(A_i^0)^{-1}\), the principal logarithm exists. In each active patch it satisfies
\[
   u_{x,i}=\operatorname{Ad}(J_c(x))(d_1^*B_c)_{x,i}
                          +O_L(n^3\lambda/A),\qquad J_c=L_c S_c R_c Q_c .
\]
Indeed after exact conjugation of the exponential the right factor is
\(L_c(x)A_i^0 L_c(x+i)^{-1}(A_i^0)^{-1}+O_L(n^3\lambda/A)\).
This is within \(O_L(n^3\lambda/A)\) of identity. The logarithm is Lipschitz in this neighborhood. Average at the link base and move the multipliers inside \(d_1^*\) once more. Since \(\|\nabla J_c\|_\infty\lesssim_L n/A\), this gives
\[
     T_0=\sum_c\sigma_c\operatorname{Ad}(J_c)B_c,\qquad
     u=d_1^*T_0+E,\qquad
     \|T_0\|_\infty\le C_F\lambda L,\qquad
     \|E\|_\infty\lesssim_Ln^3\lambda/A .                               \tag{8}
\]
The face multipliers use the face base and vanish off their supports. No power of the aspect ratio is needed on the leading potential.

## 5. A rectangular inverse and an exact slice representative

For a mean-zero imaginary site field k, \(w\in\mathscr V\) and constant h, put
\[
    q_{x,i}=k_x-\operatorname{Ad}(A_i^0)k_{x+i},\qquad
                    \mathcal M(k,w,h)=q+w+h .
\]
This map is an isomorphism with
\[
  \|\nabla k\|_\infty+A^{-1}\|k\|_\infty+\|w\|_\infty+|h|
      \le C L^{5M+1}\|\mathcal M(k,w,h)\|_\infty .                  \tag{9}
\]
Indeed h is the mean. Write \(\sigma_i=1-e^{\mathrm i p_i}\), \(\rho^2=\sum_i|\sigma_i|^2\), \(H_i(p)=I-e^{\mathrm i p_i}\operatorname{Ad}(A_i^0)\) for the symbols in this paragraph. On nonzero labels the inverse for k is \((\sigma^*H)^{-1}\sigma^*\), and the w multiplier is \(I-H(\sigma^*H)^{-1}\sigma^*\). Since \(|\sigma_i|\ge4/N_i\) for nonzero components and \(2|a_i^0|\le\pi/N_i\),
\[
          \|\sigma^*H-\rho^2 I\|\le(\pi/4)\rho^2 .
\]
At radii above a sufficiently large constant times \(L^M/A\), the same inversion on smooth annuli has derivative bounds of order minus one for k and zero for w and \(\nabla k\). Indeed on each such annulus the constant perturbation of H from the ordinary gradient is small compared to the radius. Differentiation of the inverse gives one additional reciprocal radius per derivative. A smooth symbol of order l localized at radius s with these bounds has Fourier coefficients bounded by \(C s^{4+l}(1+s|x|)^{-6}\) by integration by parts. Periodizing those coefficients on the rectangular lattice gives first norm \(O(s^l)\) regardless of aspect. Sum the shells. Below the smooth range there are at most \(C L^{4M}\) grid labels. Each individual Fourier projection has first norm one. On those labels k costs \(CA\), its gradient costs C and w may cost \(C L^M\), including when some \(p_i=0\). This proves (9).

Choose \(Z=n^3\lambda L^J/A\) with J large enough for the contribution of E in (9) to be at most \(Z/3\) at large t. Consider the closed convex domain with the left side of (9) at most Z and \(\|T\|_\infty\le 2 C_F\lambda L\). Set \(v=d_1^*T+w\), and seek
\[
              u_{x,i}=\log(e^{k_x}e^{v_{x,i}}e^{h_i}e^{-k_x+q_{x,i}}).
\]
Write \(\mathcal N\) for the right side minus \(d_1^*T+\mathcal M(k,w,h)\). On this domain \(AZ=o(1)\) by a power and \(\|q\|_\infty\le C L^M Z\). At \(q=h=0\) the logarithm equals \(\operatorname{Ad}(e^{k_x})v_{x,i}\) exactly. Its derivatives in q and h differ from identity by at most \(C(|k_x|+|v_{x,i}|+|q_{x,i}|+|h_i|)\) along the segment from zero. For \(B_x=\operatorname{Ad}(e^{k_x})-I\), we have \(\|B\|_\infty\le C AZ\) and \(\|\nabla B\|_\infty\le C Z\). The product rule gives
\[
             \|\mathcal N-d_1^*(B T)\|_\infty
                         \lesssim_L Z(AZ+\lambda L) .              \tag{10}
\]
In particular the leading conjugation is absorbed in the potential, using one common coefficient in all directions.

Use the continuous map
\[
       T_{\rm new}=T_0-B T,\qquad
       (k,w,h)_{\rm new}=\mathcal M^{-1}\big(E-\mathcal N+d_1^*(B T)\big).
\]
Equations (8)–(10) give a self-map, since any fixed log power times \(AZ+\lambda L\) tends to zero. Brouwer gives a fixed point. The sum of the fixed point equations is precisely the desired logarithm identity. Since \(-k_x+q_{x,i}=-\operatorname{Ad}(A_i^0)k_{x+i}\), the new frame is \(G(x)^{-1}e^{k_x}\) and \(a_i=\log(e^{h_i}A_i^0)\). Pin at zero by a common conjugation of all coordinates. This preserves the bounds. In particular
\[
   \max_i N_i |a_i|\le\pi/2+O(AZ),\qquad
   A\,{\rm dist}(a,\mathcal C)\lesssim_L n\sqrt\lambda+AZ=o(\lambda^{1/4})
\]
by (6). This proves the angle and decomposition assertions of (2).

## 6. All rectangular frequency cuts

For \(s\ge d\) each one-dimensional contiguous low-frequency projection has first norm \(O(1+\log N_i)\) by the geometric sum for the Dirichlet kernel. The product costs \(O(L^4)\). Before this projection insert a smooth periodic low cutoff equal to one on \(\rho_\infty<s\), supported in \(\rho_\infty\le C s\) for small s. Its first-difference kernel has first norm \(O(s)\) by the Fourier coefficient and periodization argument in §5. This works even when one or more directions have no nonzero labels in the support. At order-one or larger s use the identity cutoff. Hence
\[
        \|P_{<s}v\|_\infty\le C L^4(s\|T\|_\infty+\|w\|_\infty).
\]
Since \(n^3\lambda^{.04}=o(1)\) and \(s\ge d\), subtract the two low projections to obtain (2) with any \(P_0>\max(5,J+4)\). The estimate is deterministic on the same witness for every pair of endpoints, including the bottom scale. No application of a smooth continuum inverse at frequencies below the first discrete mode is needed.

## 7. Injectivity in each sign

We prove the required form of R375 for the full domain (1). Let \(B_e\) be a real skew-symmetric matrix array on links with mean zero in each direction and \(d_0^*B=0\) componentwise. Write \(B_I=P_I B\) and put
\[
              \eta(B)=\sum_{I=[q,s)} q^{-1}\|B_I\|_\infty .
\]
For a quaternion site array k and \(l_e=B_e k_x\), let \(\Pi_0\) take the site mean separately in each direction. Then
\[
      \|\Pi_0 l\|_2\le C\eta(B)\|d_0k\|_2,\qquad
      |\langle d_0 k,l\rangle|\le C\eta(B)\|d_0k\|_2^2 .              \tag{11}
\]
For the first estimate only the site modes with \(\rho_\infty\ge q\) can contribute against \(B_I\), so use Parseval on those modes. For the second estimate, the bilinear form
\[
       \tfrac12\sum_{x,i}\langle u_x-u_{x+i},(B_I)_{x,i}
                                         (v_x+v_{x+i})\rangle
\]
is symmetric. Its antisymmetric difference is the sum of the two end evaluations with opposite signs, zero by \(d_0^*B_I=0\). On equal inputs it gives the pairing in (11) by skew symmetry. The pairing of two site inputs below \(q/3\) vanishes by the circular chord triangle inequality. Place an input at or above \(q/3\) in the undifferenced slot of each remaining term by symmetry. Its second norm is at most \(3\|d_0k\|_2/q\). Sum over bands. The proof applies also to imaginary site fields and skew endomorphisms of the imaginary subspace.

Suppose two triples give the same links within one sign image. Write \(k_x=(g'_x)^{-1}g_x\), \(A_i=e^{a_i}\), \(A'_i=e^{a'_i}\), and \(R_i q=A_i' q A_i^{-1}\). The exact link equation gives
\[
 E_e=k_x-R_i k_{x+i}=(I-e^{-B_e})k_x,\qquad
                       B_e q=v'_e q-q v_e .
\]
These B satisfy (11). Put \(b_*=\|B\|_\infty\). For the power-separated partition in (1),
\[
       b_*=O(\lambda^{.96} L^P),\qquad
       \eta(B)=O(\lambda^{.96-\Delta}L^P).
\]
Thus \(b_* L^M+\eta(B)=o(1)\). Factoring \(I-e^{-B_e}\) as \(\int_0^1 e^{-s B_e}\,ds\) times \(B_e\) gives
\[
                       |E_e-B_e k_x|\le C b_* |E_e| .               \tag{12}
\]
This relative error is important at large A.

The angle caps give \(\|R_i-I\|\le 1.1\pi/N_i\). The same nonzero-component comparison as in §5 therefore yields
\[
             \langle d_0 k,E\rangle\ge (1-1.1\pi/4)\|d_0 k\|_2^2 .
\]
A coordinate with \(p_i=0\) contributes zero to this pairing. On nonconstant modes,
\[
       \|(I-\Pi_0)E\|_2
        \le\|d_0k\|_2+C(L^M/A)\|k-\Pi_0k\|_2
        \le C L^M\|d_0k\|_2 ,
\]
using the scalar frequency floor. For the constant mode use (11)–(12) to obtain
\(\|\Pi_0 E\|_2\le C\eta(B)\|d_0 k\|_2+C b_*\|E\|_2\).
Thus \(\|E\|_2\le C L^M\|d_0 k\|_2\) after absorption. Pairing (12) with the gradient and using (11) now gives the upper bound
\[
           |\langle d_0 k,E\rangle|
                 \le C(\eta(B)+b_* L^M)\|d_0 k\|_2^2 .
\]
The coefficient tends to zero. It follows that k is constant, hence one by the pin, and \(E=0\). The constants \(A_i,A_i'\) and then the link exponentials agree. The angle caps and the \(o(1)\) maximum norms of both transverse fields give equality of all principal logarithms. This proves injectivity.

## 8. Nonsingularity and the mass comparison

Here are details at nonzero v. First use mean-zero site velocities \(\xi\), angular velocities c and transverse velocities \(w\in\mathscr V\). Trivialize the link velocities on the right after removing the fixed site frames. Write \(V_e=\operatorname{ad}v_e\) and \(J_z=\int_0^1 e^{s\operatorname{ad}z}\,ds\). The differential in these frames is
\[
 Y_e=\xi_x+J_{v_e}w_e+e^{V_e}
                     \big(J_{a_i}c_i-\operatorname{Ad}(A_i)\xi_{x+i}\big).
\]
Set \(E_e=\xi_x-\operatorname{Ad}(A_i)\xi_{x+i}+J_{a_i}c_i\). Multiplying by \(J_{v_e}^{-1}\) gives exactly
\[
     J_{v_e}^{-1}Y_e=J_{-v_e}^{-1} E_e-V_e\xi_x+w_e .
\]
Consider its kernel. Since \(J_{-v_e}^{-1}=I+O(\|v\|_\infty)\), it follows that
\(E_e=V_e\xi_x-w_e+O(\|v\|_\infty |E_e|)\).
The mean and gradient tests in §7 kill w and are unaffected by the constant angular term in the gradient pairing. Apply (11) to \(B_e=V_e\). The nonconstant estimate on E is identical, as is the lower pairing since \(\|\operatorname{Ad}(A_i)-I\|\le 1.1\pi/N_i\). Thus \(d_0\xi=0\) and \(E=0\). The mean-zero condition gives \(\xi=0\), the invertible \(J_{a_i}\) give \(c=0\), and then \(w=0\).

Mean-zero and pinned velocities give equivalent differentials. Subtract the value \(\xi_0\) at the pinned site from every site velocity and add \([\xi_0,v_e]\) and \([\xi_0,a_i]\) to the transverse and angular velocities. This is precisely the infinitesimal simultaneous conjugation leaving the links fixed. The shear preserves the slice and is invertible between the two choices of site velocities. The differential is square since the gradient and constant link spaces are the orthogonal complement of \(\mathscr V\). Its trivial kernel proves nonsingularity in the pinned chart.

Finally each wrapping sign is a Haar-preserving multiplication of links by central signs with trivial elementary plaquette product. All sixteen image integrals therefore equal \(Z_0\). The union covers at least \(1-O_F(t^{-F})\) of the actual probability by (2). The union bound and inclusion in the full space give (3). Injectivity and nonsingularity justify evaluating \(Z_0\) by one chart integral with its full volume Jacobian.

**Limit.** This establishes the rectangular placement and single-image change of variables under the reference hypotheses. It supplies no estimate for the transverse integral at the new aspect, the angular dependence of its normalization, or the physical excited-state sum.
