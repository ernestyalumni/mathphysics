# YM-SEED71qvzxns. High conditional expansion through the eighth-order constant

## Result and inputs

This is a supplement to SEED71qvzxnp (NP), in the notation of NP (1)–(3), with modified exponents. Uppercase suffixes stand for the corresponding SEED71qvzx notes. Use the ordinary periodic four-dimensional SU(2) Wilson chart on \(b\le N_i\le 2b\), with unit quaternion price \(1-\operatorname{Re}U_f\), Haar reference, and the **full** product chart \(e^{v_e}e^{a_i}\) of MJ (3). No selection is made among gauge images. Let
\[
 \begin{gathered}
  \lambda=t^{-1/2},\quad L=\log t,\quad d=b^{-1}\asymp\lambda^{2+\sigma},
  \quad\theta=d/\lambda,\qquad R=\lambda^\zeta,\quad r=\lambda^{1+c},\\
  0\le\sigma<3/4,\qquad c=\sigma+\tau,\qquad
                   \zeta=\sigma+3\tau<3/4,\qquad \tau>0 .          \tag{1}
 \end{gathered}
\]
Keep the angle region and product cutoffs of NP exactly. On the mean-zero co-closed slice take frequencies S below r, M from r through just below R and H from R up, in \(\rho_\infty(p)=\max_i |1-e^{\mathrm i p_i}|\). Write \(v=\lambda(x+y),\ x=z+m\), with \(z,m,y\) respectively in S, M, H. In particular
\(\|z\|_\infty<\epsilon\theta,\ \|m\|_\infty<RL^{12},\ \|\lambda y\|_\infty<c_*R,\ |a|=O(d)\).
The chart constants are sufficiently small and fixed. D is the positive ordinary Laplacian, \(G=P_HD^{-1},\ A=G^{1/2}\) with zero extensions. Counting norms are used on fields. Bounds \(O_L\) and \(\lesssim_L\) absorb fixed powers of L. The sign \(\ll\) denotes a strict power saving.

Set \(V=tS_a(v)-j_a(v)\) where \(j_a\) is the actual log Jacobian, and \(\Psi(x)=-\log\int_H e^{-V}dy\) on the fixed domain. Take \(E_H\) in the actual high conditional at x, then E over m given z in the \(\exp(-\Psi)\) law, all at the same fixed a. Derivatives of V and \(\Psi\) use scaled variables. Derivatives of \(j_a\) use v. Grades count powers of \(\lambda\) with \(a/\lambda^2\) frozen. Let \(C_{\le j},H_{\le j}\) denote the formal coordinate score and low Hessian through grade j including their powers, and \(\mathcal P\) the displayed part of NA (13). Define two direct determinant prices
\[
 \begin{split}
 D_1(x)&=-\lambda P_{S+M} E_H[j'_a(v)-(j'_a(v))_{\le3}],\\
 D_2(x)&=-\lambda^2 E_H[j''_a(v)-(j''_a(v))_{\le2}].
 \end{split}                                                      \tag{2}
\]
Here the grades in parentheses count powers inside the unscaled derivatives. Thus the scaled direct polynomials include grade four. We only use \(D_2\) on low slots.

**Conditional conclusions.** The high mean and the projected cubic estimate NP (4) hold with \(\|E_Hy\|_\infty\lesssim_L\lambda\). The joint comparison NK (5) and mixed estimate NP (15) hold. Under the temporary middle hypothesis \(\|Em\|_\infty\le\epsilon\theta\), we get
\[
 \|E(\Psi'-C_{\le4}-D_1)\|_\infty
                         \lesssim_L\lambda^5R+\lambda^6/R.          \tag{3}
\]
In particular \(\|E D_1\|_\infty\lesssim_L\lambda^5R+\lambda^6/R\) suffices for the middle mean bootstrap. Under the same temporary bound, or once the middle continuation has closed, at unit soft marks h,k the Hessian comparison is
\[
 \begin{split}
 E(\Psi''-H_{\le4})[h,k]={}&
       \lambda^6\mathfrak M_6^{[4]}[h,k]+\lambda^8\mathfrak M_8^{[4]}[h,k]
                              +E D_2(x)[h,k]\\
   &+O_L(\lambda^5R+\lambda^{6+\sigma}/R+\lambda^6r/R^3+
                                             \lambda^7/R^2).        \tag{4}
 \end{split}
\]
The \(\mathfrak M_n^{[4]}\) are the signed coefficients of the scaled negative log high integral Hessian at \(x=0,a=0\), with action untruncated and **only in this formal coefficient** using the degree-four Taylor polynomial of \(j_0\). The two signed constants and direct averages in (2) are separate inputs. In (4) we do not use a bound on either signed constant.

**Conjectured**, conditional on paper **Source-claims** for the deterministic chart inverse and Hessian estimates NK §3, the fixed-volume identities and rooted sums in NA §§2–5, the conditional and graph methods of NH, NN, NP and their cited antecedents. We check the changes at (1). In particular the coarse remainders in the statement of NP cannot all be used at these powers.

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
git ls-tree -r --name-only a7f786d8e "$N" | grep -E '/YM-(R(369|373|375)-|SEED71qvzx(mj|n[ahk-r])-)'
~~~

### 1. The high endpoint

The initial chart comparison uses \(\lambda R/r\ll1,\ \lambda\ll R\). As in NP §1 the high Hessian is at least \(D/2\) on H. Its Poincaré and centered linear estimates including linear tilts hold with the same metric. We show that every fixed p satisfies
\[
 \begin{split}
 B&=G\mathcal U,\qquad \mathcal U=\nabla_y V-Dy,\\
      \sup_i\|B_i\|_{L^p(E_H)} &\lesssim_{L,p}\lambda,\qquad
      \|E_Hy\|_\infty\lesssim_L\lambda,\\
 \sup_i\|(GU_1(Y))_i\|_{L^p}&\lesssim_{L,p}1,\qquad
 U_1(Y)=P_H S_3[x+Y,x+Y,\cdot]/2 .                                  \tag{5}
 \end{split}
\]
Here \(S_j=S_0^{(j)}(0)\), and \(Y=u y+\sqrt{1-u^2}\,y_G\) with \(0\le u\le1\) and \(y_G\) independent Gaussian of covariance G. Any fixed probability norm can be used on the other random quantities below unless specified.

Temporarily require \(\|E_Hy\|_\infty\le R,\ X=\sup_i\|B_i\|_{L^2(E_H)}\le\lambda L^K\) for a sufficiently large fixed K. As in NP this gives polynomially negligible high boundary terms to all orders used and a high maximum \(O_L(1)\) in fixed moments. We suppress the negligible terms throughout. Expand
\[
              \mathcal U=\lambda U_1(y)+\lambda^2 U_2(y)+O_L(\lambda^3)
\]
in maximum norm. This uses just the first-order Jacobian gradient comparison. In \(U_2\) the action supplies the local third power in \(x+y\) and a linear angle change of the action Hessian multiplying \(x+y\). The determinant supplies its linearized gradient. Spatially constant first variations are projected out. The linear terms have bounded operator norm up to logarithms and bounded rooted sums up to logarithms, by NA §2. The derivative of \(\mathcal U-\lambda U_1\) has operator norm \(O_L(\lambda^2)\).

The two integrations by parts of NP (5) give
\[
 E_H y=-E_H B,\qquad E_H yy^*-G=-E_H[(\nabla B)G]+E_H BB^* .
\]
Since the columns of G have second norms \(O_L(1)\), the entrywise second-moment error is \(O_L(\lambda R+\lambda^2)+O(X^2)=o(R^2)\). This uses the leading local derivative at \(x+E_Hy\), of size \(O_L(R)\) before \(\lambda\), and \(\lambda\ll R\). Therefore the centered estimate and mean argument in NP §1 give the last line of (5). In particular the mean uses the fact that the Gaussian pair in the cubic is spatially constant and killed by G. The same proof works with the interpolated Y.

To improve X we must also use the structure of \(U_2\). Its image under G has centered component moments \(O_L(1/R)\) by NP (3), since the column of G costs \(O_L(1)\), \(\nabla U_2\) costs \(O_L(1)\) in operator norm and A costs \(1/R\). For the mean, the single-coordinate identity gives
\[
       E_H y_i y_j y_k
       =G_{ij}E_H y_k+G_{ik}E_H y_j-E_H(B_i y_j y_k).
\]
The result is \(O_L(R)\) uniformly, since \(X\ll R\). The same bound holds for the local third powers with x added and for the means in the linear terms, by their rooted sums. Thus \(\sup_i\|(G U_2)_i\|_{L^p}\lesssim_L 1/R\) using the first norm of G for the mean. Consequently
\[
                X\lesssim_L \lambda+\lambda^2/R+\lambda^3/R^2 .
\]
This strictly improves the temporary bound with K fixed larger than the logarithmic costs of the centered estimates and the terms independent of X. All K-dependent terms above have a power saving. The mean bound improves since \(\lambda\ll R\). At zero x, translation kills the means of y and both projected outputs, so the centered estimates and the crude \(O_L(\lambda^3/R^2)\) suffice already there. Continue on the segment to x and then use the fixed-p bounds just proved. This gives (5) without any assumption \(\lambda^2\ll R^3\).

### 2. Fixed-input estimates before using the middle law

Use the deterministic determinant comparison of NP §2 with (5). It only needs \(\lambda\ll R\), the high mean \(O_L(R)\), and the chart estimates just checked. Thus in fixed high moments
\[
   \mathcal U=\sum_{j=1}^4\lambda^j U_j+\mathcal U_*,
   \quad \|\mathcal U_*\|_\infty+
           \|\nabla_y\mathcal U_*\|_{\rm op}\lesssim_L\lambda^4R,
   \qquad \|D_2(x)\|\lesssim_L\lambda^4R.                           \tag{6}
\]
NP (9) holds at fixed x. Its proof uses \(\|G\nabla\mathcal R f\|_2\lesssim_L1\) in fixed moments for the leading cubic \(f=S_3[h,x+y,x+y]/2\), with h a low unit test. Here \(\mathcal R\) is the positive inverse Ornstein–Uhlenbeck operator on the high Gaussian with constants removed. The centered Hilbert–Schmidt bound uses only comparable high lengths and the normalized inverse-fourth sum, and the deterministic part uses \(\|x+E_Hy/2\|_\infty\lesssim_L R\). Also
\[
       {\rm sd}_H\big((G\nabla\mathcal R f)\cdot\mathcal U\big)
                                    \lesssim_L\lambda/R             \tag{7}
\]
by the product rule in NP §3 and (5).

In the coordinate mean retain the action through grade five. In the Hessian mean retain it through grade six. In both retain the direct determinant through grade four as in (2). In the Hessian covariance use each score through grade four, modulo terms independent of y. Denote the resulting averages in the true conditional law by \(C_*,H_*\), with the negative sign on the covariance. Thus the direct coordinate error besides \(D_1\) is \(O_L(\lambda^6)\), and the direct Hessian action error is \(O_L(\lambda^7)\).

Apply the NP §§4–5 recursion with terminal \(\mathcal U_*\), now through grade **fifteen**. All polynomials used have the rooted bounds there. In particular the extra direct coordinate term uses only local action vertices. For an ordinary term stopped above grade fifteen the estimate is \(O_L(\lambda^{16}R^{-14})\) by NP (11) and \(\lambda\ll R\). For a term with \(\mathcal U_*\), use the original NP (12) reasoning. Its first possible grade is five in the general row, six with two soft marks. The respective fixed-x charges are \(O_L(\lambda^5)\) and \(O_L(\lambda^6/R)\) since the grade-four terminal brings two extra R powers in NP (11) and one more by (6). The fixed number of steps and moment orders used here does not depend on the box size.

For clarity, the NP (13) graph estimates imply the following scalar Gaussian costs at fixed x for \(4\le n\le15\), including stored x leaves of maximum norm \(O_L(R)\) and omitting logarithms.
\[
\begin{array}{c|cc}
      & n\ {\rm even}& n\ {\rm odd}\\ \hline
 C_* &\lambda^n R^{5-n}&\lambda^n R^{6-n}\\
 H_* &\lambda^n R^{4-n}&\lambda^n R^{5-n}
\end{array}                                                        \tag{8}
\]
Every graph consists of an explicit connected tree and subsequent Gaussian pairings, all edges supported in H. At most three external legs exclude any bridge. This gives the no-bridge bound in NP (13) for one mark and one or two x's, or for two marks and zero or one x. The general bound there suffices from two additional x's onward. Parity gives the table since no-x terms vanish at a projected coordinate. The same dyadic proof uses only fixed graph size.

Consequently, in the whole low space at fixed x,
\[
   \|\Psi''-H_{\le4}\|
       \lesssim_L \lambda^4R+\lambda^5+\lambda^6/R^2 .               \tag{9}
\]
All later costs fit, in particular \(\lambda^{16}R^{-14}\ll\lambda^6/R^2\). The fourth coefficient in this comparison is complete by NP §5. Retain the term \(\lambda^6/R^2\) in (9) since it may exceed \(\lambda^4R\). The general error after grade three remains \(O_L(\lambda^4)\ll\lambda^2R^2\). The fourth-order mixed estimate from NP (15) adds \(O_L(\lambda^2 dR+\lambda^4R^2)\) to (9) when comparing with \(\mathcal P\), using translation for the x-independent part. Even the term \(\lambda^6/R^2\) divided by \(\lambda dR\) is small since \(3-\sigma-3\zeta>0\). Thus
\[
 \Psi''|_M\asymp D|_M,\qquad
 \|P_M(\Psi''-\mathcal P)P_S\|\ll\lambda dR.                         \tag{10}
\]
This uses NK (5) with the general row as in NP, valid since \(\lambda R/r\ll1\). In particular the joint curvature and mixed estimates so far were obtained before assuming any bounds on the middle means.

### 3. Joint determinant bounds for terminal terms

Temporarily suppose \(\|\mu\|_\infty\le\epsilon\theta\), where \(\mu=Em\). All estimates in this section are in every fixed moment under the **joint** law \(E E_H\), uniformly at fixed allowed z and a. With this qualification we improve (6) to
\[
 \|\mathcal U_*\|_\infty+
       \|\nabla_y\mathcal U_*\|_{\rm op}\lesssim_L\lambda^5.          \tag{11}
\]
The same price applies to the high gradient norm of the remainder after grade four of \(V'[h]\) at any low unit h. The proof also gives a joint unsigned \(O_L(\lambda^5)\) price on both quantities in (2). This last price on the **direct** terms needs separate improvement for the intended powers.

Use the determinant kernels of NP §2. Write \(I+\Delta\) for the complement matrix of MJ (3), P for the projection onto gradients and constants, K for a member of the fixed kernel list, and \(H'\) for an origin first mark as in NP (6). The useful split here is at
\[
                            Q={\bf1}_{\rho\le4\theta}.
\]
It lies between the original bands since \(r\ll\theta\ll R\). Each dyadic component at scale \(q\ge\theta\) of y or m has maximum \(O_L(q)\) by the inverse diagonal, (5) and the temporary middle bound. Sharp restrictions in \(\rho_\infty\) cost logarithms, including any component split at a band endpoint. All frequencies below \(\theta\) together, including z, cost \(O_L(\theta)\). Thus the linear term \(P\operatorname{ad}v B_0P\) from a band at \(q\ge\theta\) has norm \(O_L(\lambda)\) by R369 (7). On the lower part its diagonal size is \(O_L(\lambda\theta)=O_L(d)\), and output above \(4\theta\) forces input above \(2\theta\). The angular and nonlinear terms use the same bounds as in NP §2. In particular the terms of size \(O_L(\lambda^2)\) without a d factor multiply an order-zero projection. Therefore
\[
   \|\Delta(I-Q)\|+\|(I-Q)\Delta\|\lesssim_L\lambda .
\]
We also have
\[
   \|Q\Delta H'\|_{\rm HS}+\sup_j\|e_j^*K\Delta Q\|
                                  \lesssim_L d+\lambda^2 .
\]
Indeed at \(q>16\theta\) the restricted inverse kernel has first norm \(O(1/q)\) and the multiplier has size \(O_L(\lambda q)\). For the row estimate the last kernel \(B_0P Q\) has row second norms \(O(\theta)\). For the projected column \(Q P\) has column norms \(O(\theta^2)\). As in NP (6) use the row estimate \(O(\theta)\) on \(KQ\) or the operator bound \(O(1/\theta)\) on \(K(I-Q)\) after this column estimate. At \(q\le16\theta\) use MJ (4) directly with the diagonal sizes \(O_L(d+\lambda^2)\).

Inserting Q and \(I-Q\) between the deltas and using the same single-coordinate convolution as in NP §2 now gives
\[
   \|\Delta^2 H'\|_{\rm HS}+
    \sup_j\|e_j^*K\Delta^2\|+\sup_i\|\Delta^2 P e_i\|
                                            \lesssim_L\lambda^2 .
\]
The quadratic inverse expansion for the unscaled determinant Hessian pairs one of these bounds with \(O_L(\lambda)\), and the cubic inverse expansion for a coordinate gradient pairs two of them. Hence the remainder after degree two of \(j''\) costs \(O_L(\lambda^3)\) in operator norm, and that after degree three of \(j'\) costs \(O_L(\lambda^4)\) in maximum norm. The trace argument of NP (7) is unchanged. Ordinary-to-weighted degree changes obey these bounds by \(|a|=O(d)\lesssim\lambda^2\). Including the scaling and the local action errors proves (11).

### 4. Consequences in the actual conditional law

Use (11) only after averaging the conditional estimates over m. In the recursive identities an insertion of \(\mathcal U_*\) stops its branch immediately. It is evaluated at the original y. All Ornstein–Uhlenbeck interpolations in that branch occur in the other, polynomial vertices. In a covariance stopped at this insertion the Poincaré gradient can hit \(\mathcal U_*\), in which case (11) supplies the operator bound on the arriving vector. Use Hölder in the actual high law, then in the middle law, or Jensen to bound the outer moment of a conditional moment by the joint one. The other polynomial factors have all required fixed moments uniformly at x by (5), the local rooted bounds and the argument of NP (11). Thus the improvement does not assume a moment bound on the terminal derivative at a Gaussian-shifted field or a worst-case x. The true terminal charges including ordinary terminals are now
\[
    O_L(\lambda^6/R+\lambda^{16}/R^{14}) \quad\text{in general},
    \qquad O_L(\lambda^7/R^2+\lambda^{16}/R^{14})
                                       \quad\text{on two soft marks}.
\]
In fact (11) gains \(\lambda/R\) over (6). The last term is absorbed in the two-soft charge as \(9-12\zeta>0\).

Similarly let \(R_h\) be the grade-four covariance-input remainder of NP §3. Its conditional standard deviation costs \(O_L(\lambda^5/R)\) in fixed outer moments by (11). The score starting at grade two costs \(O_L(\lambda^2/R)\) in conditional standard deviation. For the leading \(\lambda f\), one integration on f gives the joined expectation \(E_H[(G\nabla\mathcal R f)\cdot\nabla R_h]\) before its factor \(\lambda\), and the remaining conditional covariance with the variable in (7). Thus the complete covariance replacement after averaging costs
\[
                 O_L(\lambda^6+\lambda^7/R^2) .                    \tag{12}
\]
This includes replacement at both slots. It is independent of the direct determinant estimate still needed in (2).

For the coordinate, (8) at grades five and six costs \(O_L(\lambda^5R+\lambda^6/R)\). Every higher row fits that cost by \(\lambda\ll R\), and so do the coordinate action error and the true terminals. This proves (3).

To justify the middle continuation use NA (15)–(20) under the temporary bound. The general estimate after the leading cubic is \(O_L(\lambda^2R^2)\ll dR\). The four ratios in NH (10) have exponents \(c-\sigma,\zeta+\sigma-2c,\zeta-\sigma,\zeta-c\), all positive, and (10) gives the mixed precision for NA (25). In particular \(Ex=O(\theta)\) entrywise and
\(\sup_{i,j,k}|Ex_i x_j x_k|\lesssim_L\theta R^2\)
by NA (20), including the means. Apply these estimates to the fourth Gaussian coordinate coefficient as in NP §6, using the absolute sums before the x leaves to obtain
\[
              \|E(C_{\le4}-C_{\le3})\|_\infty
                 \lesssim_L \lambda^4\theta+\lambda^4R^3 .
\]
The linear and cubic parts use \(Ex\) and the triple expectation respectively. For \(\sigma\ge1/2\) both displayed terms fit the right side of (3), since \(\sigma+\zeta>1\) and \(2\zeta>1\). For the whole range (1) their exponents after dividing by \(\theta r^2\) are \(2-2c\) and \(1+3\zeta-\sigma-2c\), both positive.

The corresponding exponents for \(\lambda^5R,\lambda^6/R\) are \(2+\zeta-\sigma-2c,\ 3-\zeta-\sigma-2c\), also positive. The other terms of NP (16) after keeping the lower part of NA (14) have exponents \(2\zeta-2c,\ 3\zeta-\sigma-2c,\ 1+\sigma+\zeta-2c\). In particular the \(\lambda^3R^3\) term comes from the coordinate derivative involving \(\mathcal L_3[x^2]\) and \(\mathcal T_5[x^4]\) with the rooted sums of NA (11). Thus if the direct input \(\|E D_1\|_\infty\ll\theta r^2\) holds under the temporary hypothesis, the same mean equation NA (21) gives \(\|\mu\|_\infty\ll\theta\). Translation at zero z and continuity close the bootstrap. No signed soft Hessian bound was needed for this step.

### 5. Soft Gaussian terms with low leaves

Write p for the number of x leaves at total grade n, with both marks soft. All Gaussian terms use only the retained tensors in §2. For reference, NP (13) gives a cost per diagram, before the p leaf factors, of \(O_L(\lambda^nR^{4-n})\) without a bridge and \(O_L(\lambda^nR^{2-n})\) in general. The graph is connected and every pairing and recursive edge is supported in H. The proof uses a maximum-scale tree, first norms along that tree, maximum norms on complementary edges, and rooted absolute sums. We may therefore apply moments of the specified x entries after the frequency tests. This concerns the actual middle average of the Gaussian coefficient, with no Gaussian substitution in m.

* At \(n=5\), p is odd. The terms with one and three x leaves cost \(O_L(\lambda^5\theta/R)=O_L(\lambda^{6+\sigma}/R)\) by the same mean and triple estimates as in §4. The one-leaf graph has no bridge. The higher terms cost \(O_L(\lambda^5R^2)\).
* At \(n=6,8\), four or more leaves cost \(O_L(\lambda^n R^{6-n})\), as do two leaves in a graph without bridges. In a graph with a bridge and two leaves, each side must contain one mark and one x. Indeed a side with zero or one external momentum would force the bridge below R, and the two soft marks alone would give length at most \(2r<R\). Both x frequencies therefore have \(\rho_\infty\ge R-r\) by the chord triangle inequality. Replace each x by its projection onto \(R-2r\le\rho_\infty<R\) before the absolute bound. Its maximum costs \(O_L(\sqrt{Rr}+\theta)=O_L(\sqrt{Rr})\) in fixed middle moments. The shell has at most \(C W R^3(r+d)\) modes and inverse diagonal \(O(Rr)\). The middle mean costs \(O_L(\theta)\) by the sharp rectangular first norms. Here \(1+2\sigma-\zeta-c=1-4\tau>0\) by (1). Consequently the charge is \(O_L(\lambda^n r R^{3-n})\), bounded by \(O_L(\lambda^6r/R^3)\) at either grade.
* At \(n=7\) the crude charge is \(O_L(\lambda^7/R^2)\). At \(9\le n\le15\) (8) starts with \(\lambda^9/R^4,\lambda^{10}/R^6\). Both are bounded by \(\lambda^7/R^2\) since \(3-4\zeta>0\), and subsequent terms gain powers of \(\lambda/R\).

Here a bridge refers to a single edge whose deletion disconnects the multigraph. The shell restrictions are exact consequences of translation invariance before summation. The tests use actual soft slots, without any widening to generic frequencies up to R in this step.

### 6. Zero leaves and the two signed coefficients

We need grades six and eight at \(p=0\). For these graphs there is no bridge. We record the refinement of NP (13) needed to treat both angular terms and missing formal terms. For grades \(j_i\ge1\), put
\(a_*=\sum_{j_i\ge2}(j_i-2)\).
Apart from \(\lambda^n\), the norm of a Gaussian term with the bounded rooted vertices is at most
\[
                  O_L\big(R^{-\max(0,n-4-a_*)}\big).               \tag{13}
\]
To see this, at a threshold of the dyadic scales in NN (8) keep the large edges. Suppose this leaves C components, u grade-one vertices without a large incidence, and \(m'\) small edges. For \(C\ge2\) one has \(m'\ge C\) by absence of a bridge, and \(n-a_*\ge2C-u\) by counting every vertex of grade at least two as two. A singleton grade-one vertex cannot have a large self-loop and still attach to the rest by two edges. Thus the cumulative inverse power \(4(C-1)-2m'-u\) is at most \(n-4-a_*\). For \(C=1\) it is nonpositive. Sum over thresholds and their polylogarithmically many assignments. This proof includes higher local action vertices of any fixed degree. All determinant vertices used in (13) have at most four derivatives.

If at least one angle occurs there is a factor \(O(\lambda^\sigma)\) from \(a/\lambda^2\). In addition (13) saves at least one power of R from the generic \(R^{4-n}\) bound whenever \(a_*\ge1\). Otherwise the only viable angular vertex in a connected diagram here is the grade-two action \(S_3[a/\lambda^2,\cdot,\cdot]\). As in NP §7 it gains its largest incident scale by a difference on a nonconstant slot. At \(C\ge2\) if this vertex is alone in its component it has no large incidence and hence supplies an extra threshold gain. Otherwise that component costs at least three grades. At \(C=1\) no saving is needed. The gain at a grade-two angular vertex can be counted once in this argument. Thus the angular terms cost
\[
                 O_L(\lambda^{6+\sigma}/R+\lambda^{8+\sigma}/R^3).
\]
The second term is smaller than the first. Keeping the \(\lambda^\sigma\) is essential here.

It remains to identify the no-x and no-angle coefficient. At fixed box and zero angle take the entire action and the Taylor polynomial \(j_0^{[4]}\) through four of the log Jacobian. Define \(\mathfrak M_n^{[4]}\) by the formal Hessian of the negative log integral over H in scaled variables at zero x. Equivalently compute all the Taylor polynomials in the expectation and covariance of the differentiated potential and use the high Gaussian recursion coefficient by coefficient. The latter is Gaussian integration by parts applied to the fixed-box expansion, with the same normalizing denominator. Let \(\mathfrak M_{n,*}\) be the corresponding scalar coefficient kept in \(H_*\) after the recursion of §2. In this comparison both quantities are unscaled coefficients before the factor \(\lambda^n\).

At zero angle all vertices from \(j_0^{[4]}\) are present at every needed grade. The vertices missing at grade six or eight are therefore local **action** vertices. The possible omissions are a direct Hessian vertex of grade at least seven, a covariance input of grade at least five, and a recursive score insertion of grade at least five. This includes all omitted \(U_5,U_6\) terms. The graph bound applies to those formal terms without requiring high-law remainder estimates for such insertions. Each missing term has \(a_*\ge3\), and (13) gives
\[
   |\mathfrak M_{6,*}-\mathfrak M_6^{[4]}|\lesssim_L1,\qquad
   |\mathfrak M_{8,*}-\mathfrak M_8^{[4]}|\lesssim_L R^{-1}           \tag{14}
\]
on both unit soft marks. In particular the weighted difference costs \(O_L(\lambda^6+\lambda^8/R)\). No derivative of order five or higher of j was introduced by completing the coefficient. The underlying true probability law throughout (2)–(12) retains j unchanged.

For comparison with the sign convention of NQ, write \(\varepsilon=\lambda^2\) and let \(C_H^{[4]}\) and \(C_{H,3}^{[4]}\) denote the coefficients of \(\varepsilon^2\) and \(\varepsilon^3\) in the **positive** log integral there with the quartic log Jacobian. Under \(u=\lambda x\), the two external marks cost \(\lambda^2\) and the potential here takes the negative log. Hence
\[
       \mathfrak M_6^{[4]}=-(C_H^{[4]})''(0),\qquad
       \mathfrak M_8^{[4]}=-(C_{H,3}^{[4]})''(0).
\]
The source convention agrees on opposite low waves since the first two separate source derivatives and the mixed derivative have outputs of frequency \(k,-k,0\), respectively, outside H. Translation diagonalizes the resulting two-mark Hessian on all low tests. This identification concerns only the zero-x coefficients and uses no high-law source insertion at an arbitrary x.

### 7. Remaining inputs

Combine (12)–(14), §5 and the direct action Taylor remainder. This gives (4). The four errors there have exponents after division by \(d^2\)
\[
            1+\zeta-2\sigma,\qquad
            2-\zeta-\sigma,\qquad
            3+c-3\zeta-2\sigma,\qquad
            3-2\zeta-2\sigma .
\]
The third is \(3-4\sigma-8\tau>0\) by \(3\tau<3/4-\sigma\). The others are positive by (1). The order-four comparison of NP §8 uses NL (1) and charges \(O_L(\lambda^2dR+\lambda^4(R^2+r+d)+d^3)\) relative to \(\mathcal P\) in absolute units. The ratios to \(d^2\) still vanish by powers since \(\zeta>\sigma\) and \(1+c>2\sigma\).

Sufficient inputs to recover the high contribution needed at NA (27) are therefore

* \(\|E D_1\|_\infty\ll\theta r^2\) under the temporary middle mean hypothesis, as used in §4.
* \(\|E D_2\|_{S,S}=o(d^2)\) in the true conditional law.
* \(\|\mathfrak M_6^{[4]}\|_{S,S}\lesssim_L1\) and \(\|\mathfrak M_8^{[4]}\|_{S,S}\lesssim_L1\), or bounds with the corresponding weighted terms \(o(d^2)\).

For the first two inputs one may equivalently use ordinary joint degrees three and two, respectively, of the unscaled derivative tensors in (2). In the first, the additional graded monomials have at least one angular factor and total weighted degree at least four inside the derivative. The largest possible scaled costs are \(O_L(\lambda^3 d+\lambda d^2)\), by rooted sums through four. They are \(\ll\theta r^2\) since \(2-2c>0\). In the second the additional costs are \(O_L(\lambda^3d+\lambda^2d^2)\), which are \(\ll d^2\) since \(1-\sigma>0\). The derivative bounds of §3 control the unsigned terminal terms, separately from the two signed direct inputs.

In particular the two formal bounds follow from NQ (1) and (6) in the stated quartic convention. NR (1) applies to \(D_2\) once its high and middle inputs are verified at (1). Section 1 here supplies its (3) with \(O_L(\lambda)\), and the other requirements follow under the temporary mean bound. Neither its inverse estimates nor its signed cubic uses \(\zeta<2/3\) with this stronger input. The direct coordinate still needs an argument.

**GAP.** This supplement stops at the high integration and the middle estimates needed to justify its use. The required direct coordinate estimate, coverage of the original torus by these charts, and any thermal or continuum conclusion require separate arguments.
