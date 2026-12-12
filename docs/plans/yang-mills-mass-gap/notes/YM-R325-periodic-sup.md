# YM-R325 | A periodic transverse chart from straight Wilson strips

## Result

Take the ordinary periodic fundamental \(SU(2)\) Wilson integral in four dimensions, with probability Haar and shifted action
\[
 S(U)=\sum_F (1-\operatorname{Re} U_F),\qquad I_N(t)=\int e^{-t S(U)}\,dU .
\]
Here the real quaternion part is half the fundamental trace. Put \(b=\lfloor t^\alpha\rfloor\) for any fixed \(0<\alpha<1/3\), and take either
\[
         N=(b,2b,2b,2b)\quad\text{or}\quad N=(2b,2b,2b,2b),
             \qquad W=\prod_i N_i .
\]
The first axis is time. All heat joins are absent. Use the transverse chart of YM-R314,
\[
 U_{x,i}=g_x e^{v_{x,i}}e^{a_i}g_{x+i}^{-1},\qquad g_0=1,\qquad
            D_1^*v=0,\qquad \sum_x v_{x,i}=0 .                     \tag{1}
\]
Here \(D_1\xi=(\xi_x-\xi_{x+i})_{x,i}\), the \(v\)'s and \(a\)'s are imaginary quaternions and the real slice of \(v\)'s is denoted by \(\mathscr V\). Write \(D\) for the positive ordinary scalar Laplacian acting componentwise on this slice with quadratic form \(\|\nabla v\|_2^2\). Use ordinary counting norms and \(\sqrt W\,|da|\) for the constant coordinates. Define
\[
 \begin{split}
 \mathcal A&=\{a:\ \max_i N_i |a_i|<0.55\pi,\quad
                             b\,{\rm dist}(a,\mathcal C)<\kappa\},\\
 \mathcal B&=\{v\in\mathscr V:\ b\max_{x,i}|v_{x,i}|<\epsilon\},
 \end{split}
\]
where \(\mathcal C\) consists of collinear four-tuples, including zero. Take \(\kappa,\epsilon>0\) sufficiently small and fixed. Write \(S_a(v)\) for the action, \(Q_a=S_a''(0)\) on the slice, and \(J(a,v)\) for the absolute Jacobian in (1) with the indicated metric.

The proposed conclusions at sufficiently large \(t\) are as follows.

1. For any fixed \(B>0\) the sixteen center sign translates of the image cover Wilson probability at least \(1-O_{\alpha,B}(t^{-B})\). The chart on this domain is one-to-one before including translates. No angular weights or injectivity between different translates are claimed.
2. Uniformly on this domain,
\[
 cD\preceq S_a''(v)\preceq CD,\qquad
       |\partial_v^2\log J(a,v)[u,u]|\le C\|u\|_2^2 .                 \tag{2}
\]
3. The cubic Taylor polynomial of the action and the log Jacobian satisfy the derivative bounds (3)–(4) below, sufficient for a separate comparison of transverse integrals.

These assertions use a small **maximum link coordinate after gauge choice**. The total ordinary curvature energy need not be small. In particular the condition \(b^4/t=O(1)\) does not occur. The remaining extensive correction to the transverse integral is a separate issue.

For precision, put \(C_a(x)=\frac16 S_a'''(0)[x,x,x]\) and \(J_*(a,v)=\log J(a,v)\). We have
\[
   |C_a''(x)[u,q]|\le C b\,\|x\|_\infty
                      \|\nabla u\|_2\|\nabla q\|_2                 \tag{3}
\]
on the slice for arbitrary \(x,u,q\). Also, with \(2\le k\le4\) and \(v\in\mathcal B\),
\[
   |\partial_v^k J_*(a,v)[u,q,x_3,\ldots,x_k]|
       \le C b^{k-2}\|u\|_2\|q\|_2
                                  \prod_{j=3}^k\|x_j\|_\infty .    \tag{4}
\]
The norm \(\|\cdot\|_\infty\) uses the largest Euclidean length of an entry. The action and Jacobian are translation invariant on the same ordinary linear slice for every \(a\). Both first derivatives there at \(v=0\) vanish.

## Labels

**conjectured**. Paper argument using the interior estimates and strip induction of YM-R312, the angle and derivative calculations of YM-R315, and the flat determinants of YM-R162 and YM-R314. The periodic adaptation is given below. These are provisional mathematical inputs. No measurement, formal replay or physical mass-gap claim.

## Evidence

### 1. A periodic strip estimate at the same bare parameter

Put \(n=2b\), \(V=n^3\) and \(T=N_1\). The needed probabilistic input is, for any fixed finite \(q\ge2\),
\[
   \left\|\sqrt t\,|U_{\partial\mathcal R}-1|\right\|_{L^q}
                       \le C_{\alpha,q}\sqrt{b\log t}             \tag{5}
\]
for a width-one straight rectangle in the periodic lift, with either axis allowed to be time and length at most \(2b\). Boundary products are ordered. Unit signs, conjugations and reversal do not affect a chord to identity.

Here is the interface to YM-R312. Its statement concerning four open arms cannot simply be evaluated at a heat endpoint with identified fields. Use the following changes in its proof, throughout with **interior** patches, at the periodic law just defined.

* Use a finite list \(0=\alpha_0<\cdots<\alpha_j=\alpha\) with \(5\alpha_i-2\alpha_{i-1}<1\), as in YM-R312 (2). At each positive exponent use target size \(d_i=t^{\alpha_i}/64\) and actual size
\[
         M_i=2\left\lfloor\frac n{2d_i}\right\rfloor,\qquad
                    R_i=\lfloor n/M_i\rfloor .
\]
At each stage write \(R=R_i,\ M=M_i\). We have \(d_i/2\le R\le2d_i\) at large \(t\), \(T\ge 8R\), \(0\le n-MR<M\) and \(V-M^3R^3\le3V/R\). In particular \(R_j\asymp b\). The inequalities of YM-R312 (5) keep their strict power slack. All patches have \(R+1\) sites per axis and \(R\) steps in time.
* YM-R314 Section 1 before the union bound gives \(\mathbb E_t e^{t|U_F-1|^2/16}\le t^C\) for every face, using the four-dimensional spatial and temporal repetition and the single-step Haar small balls. This estimate has no upper restriction on \(W\) or maximum-plaquette conclusion here. It gives the starting estimate and the individual face moments in YM-R312 (8) by integrating the tail. There are no auxiliary spins.
* Let \(P_t\) denote the ordinary shifted Wilson step on the spatial torus, and \(\lambda=\|P_t\|_{\rm op}\). Its kernel is at most one and it has nonnegative spectrum by the electric exponential series, site projection and magnetic half weights. Thus \(I_N(t)={\rm Tr}(P_t^T)\ge\lambda^T\). Retain the lower pressure estimate \(V^{-1}\log\lambda\ge b_t-C/R\) of YM-R312 (13), with its bulk constant \(b_t\) independent of the length \(b\) here. That estimate uses arbitrarily long open test paths at unchanged spatial size to bound the operator norm. Its hypotheses \(n\ge R,\ R^3\le t\) hold. In the numerator with a marked interval of \(R\) steps left intact, the complementary kernel satisfies
\[
           \sup_{x,y}P_t^{T-R}(x,y)\le\lambda^{T-R-2}.
\]
Indeed the first and last kernel rows have second norms at most one. Thus after division the cost outside that interval is at most \(\lambda^{-R-2}\). The two magnetic half weights at each cut add to the correct full weight before the bound. The complement need not consist of two independent pieces.
* For an arbitrary indicator in the spatial footprint of this patch the spatial slab argument of YM-R312 (9)–(10) gives \(\Pr(E)^{M^3}\le\Pr(E_{\rm tile})\). In a spatial slicing direction the transverse state now includes the ordinary periodic time links. At identity crossing links the crossing interactions are products of positive exponential kernels. Integrating crossing links restores the commuting gauge projection and the two internal weights are equal by reflection. This gives the same positive slab operator. In particular if \(S_*\) is this operator and \(A_*\) is the marked length-\(R\) insertion, the scalar Hölder bound in an eigenbasis of \(S_*\) uses
\[
 |{\rm Tr}(A_* S_*^{n-R})|^M
   \le ({\rm Tr}\,S_*^n)^{M-1}
            {\rm Tr}((A_*^* A_*)^{M/2}S_*^{n-MR}) .
\]
The diagonal of the positive power is at least \(|(A_*)_{ii}|^M\) by convexity. The adjoint reflects the mark. Apply the bound separately in the three axes to the entire product of previous marks. All unreplicated slabs remain at their original weight. No time repetition is used for this event.

For clarity, write \(X_F=\sqrt t\,{\rm Im}\,\widehat U_F\) in the ordered patch frame of YM-R312 Section 3, with the top spatial plane followed by downward time columns. Use its half end weights \(w\) and complementary projection \(P\) for curls of link variations vanishing on every link tangent to an artificial facet. Both time ends are artificial. The needed replicated tail on \(\mathcal E=\{\max_e|\widehat U_e-1|\le\epsilon_0/R\}\) with small absolute \(\epsilon_0\) is
\[
        \Pr_t(\mathcal E,\ \|PX\|_w^2\ge y)
                            \le\exp(C R^3\log t-y/8).             \tag{6}
\]
Indeed the two-fixed-end determinant, nonlinear projection map and interface allocation of YM-R312 (14)–(17) live inside the selected interval and are unchanged. They vary the spatial links on internal time planes off tangential lateral facets. In this integration the planes at both time ends, all time links and the shared spatial boundaries are fixed. Thus each varied link belongs to just one block. Its incident faces are exclusive to that block. An unvaried face on a shared interface occurs at most four times. This is the source of the factor \(1/4\) on the complementary projection in (17) there. The absolute choice of the exterior still allows the same Jacobian integral. Using the preceding complementary kernel bound, the tiled logarithm is at most
\[
      -(R+2)\log\lambda+
                 M^3(R^4 b_t+C R^3\log t-y/8).
\]
Insert the lower bound for \(\log\lambda\). The cost of the missing spatial cells is at most \((V-M^3R^3)R|b_t|\le C V\log t\), since \(|b_t|\le C\log t\). Also \(V/M^3\le(R+1)^3\). This proves (6) after division by \(M^3\).

All subsequent local steps of YM-R312 Sections 6–10 now apply with the heat terms identically zero. More explicitly the preceding strip bound controls hatted link deviations by \(C_q\eta\) in \(L^q\), with \(\eta=R\sqrt{\log t}/\sqrt{tR_{i-1}}\), using \(R_0=1\). This gives any fixed power tail for \(\mathcal E^c\) by \(R\eta\le t^{-\sigma}\). Estimate (6) then gives \(\|\|PX\|_w\|_{L^q}\le C_q R^{3/2}\sqrt{\log t}\). The local score in YM-R312 (21) has no differentiated ordinary faces outside the patch, because the test links vanish tangentially at both time caps as well as laterally. Its local coefficients and inverse estimates use only these bounds, the interior Green estimates and the power slack. Thus (29) there controls each partial sum of at most \(R\) central face coordinates, and the same summation by parts in the moving frame controls strips of length at most \(R/20\). A patch about such a strip embeds in the periodic box by translation. This closes the finite induction for every fixed moment order. Finally divide longer rectangles into a bounded number of consecutive shorter ones at the final size \(R_j\). The corresponding conjugated holonomies telescope and the triangle inequality proves (5). The count is bounded independently of \(t\), also for a lift going around a period.

Choose \(0<\nu<(1-3\alpha)/2\) and put \(\delta=t^\nu\sqrt{b/t}\). There are at most \(C W b\) choices of starting site, length, direction and signs. Hence, for any fixed \(B>0\),
\[
  \Pr_t\{\text{every such rectangle has chord at most }\delta\}
                          \ge 1-O_{\alpha,B}(t^{-B}),\qquad
            b\delta\,\log^k(2b)\longrightarrow0                    \tag{7}
\]
for every fixed \(k\). Indeed choose a sufficiently large fixed \(q\) in (5) and use a union bound. This is one joint event for all the required positions, including every root and every possible wrap. Independence between the strips plays no role.

### 2. Full-period discrepancies from width-one strips

On the event of (7) choose center signs on wrapping links so that each positive straight handle \(H_i\) based at zero has angle at most \(\pi/2\). Price and Haar are unchanged. Lifted rectangles retain the same chords since their net wrapping number is zero. Put \(a_i^0=N_i^{-1}\log H_i,\ A_i^0=e^{a_i^0}\) with the principal logarithm.

Exchanging a single signed step with a perpendicular straight run of length through \(2b\) costs at most \(\delta\) in chord between the two transports, by (7). Exchanging two full runs costs at most \(2b\delta\) by doing this for each step of one run. In particular \(|H_i H_j-H_j H_i|\le 2b\delta\). The quaternion commutator formula and the lower bound on the sinc function on the angle cap imply
\[
 |a_i^0\times a_j^0|\le C\delta/b,\qquad
            |A_i^0 A_j^0-A_j^0 A_i^0|\le C\delta/b .               \tag{8}
\]
Thus the constant field also has single-step versus full-run cost at most \(C\delta\), by individual plaquette swaps. Signs of steps make no difference to the estimates.

Here are the periodic frame details corresponding to YM-R315 Section 1. On the universal lift use the ordered transport \(T(z)\) from zero, taking the signed coordinate runs in a fixed order, and \(B(z)=\prod_i(A_i^0)^{z_i}\) in the same order. Put \(Q(z)=B(z)^{-1}T(z)\). For \(|z_i|\le N_i\), with \(x\) the residue of \(z\),
\[
 |Q(z)U_{x,i}-A_i^0 Q(z+e_i)|\le C\delta .
\]
Sort the appended single step past at most three later runs, canceling opposite adjacent steps. For \(0\le x_i<N_i,\ n_i'\in\{0,-1\}\), put \(Nn'=(N_i n_i')_i\). Then
\[
             |Q(x+Nn')-Q(x)|\le C b\delta .
\]
Indeed the initial whole runs to \(Nn'\) have the same transport for \(B\) and \(T\), just the ordered product of signed handles. The path to \(x\) following those runs uses the same physical links as the path starting from zero. Sorting the concatenated words uses a bounded number of exchanges of two runs, each of length at most \(2b\), and exact adjacent cancellations. This costs at most \(C b\delta\) for either transport.

Take the periodic quaternion sum \(Y(x)=\sum_{n'} w(x+Nn') Q(x+Nn')\) over all integer shifts, with \(w(z)=\prod_i(1-|z_i|/N_i)_+\). The weights sum to one. On the given fundamental box and at its positive neighbors only the shifts just considered can enter with positive weight. Hence \(|Y(x)|\ge1-Cb\delta\ge1/2\). Across a positive edge their total absolute change is \(2/N_i\). Use the new weights for the single-edge comparison. In the difference of weights subtract the common term \(Q(x)U_{x,i}\) from the weighted entries. This costs at most \(C(2/N_i)b\delta\), giving \(|Y(x)U_{x,i}-A_i^0Y(x+e_i)|\le C\delta\). Normalize \(P_x=Y(x)/|Y(x)|\). Normalization is Lipschitz on these norms and equivariant under unit multiplications. In particular \(P_0=1\), and
\[
       P_x U_{x,i}P_{x+i}^{-1}=e^{u_{x,i}}A_i^0,\qquad
                          \|u\|_\infty\le C\delta .                 \tag{9}
\]
No sum of unsigned face chords over an entire \(b\)-by-\(b\) square was used.

### 3. A maximum norm estimate during continuation

In the unpinned derivative use the mean-zero tangent \(\dot G_x=G_x\xi_x\), \(\sum_x\xi_x=0\), as in YM-R315 (8)–(10). Write \(h_i=\dot a_i,\ w=\dot v\) and \(L_z\) for the right-trivialized exponential differential. Strip off the output frames in (1). With \(A_i=e^{a_i}\) the right-trivialized velocity \(Y\) is
\[
    Y_{x,i}=\xi_x-{\rm Ad}(e^{v_{x,i}}A_i)\xi_{x+i}
          +L_{v_{x,i}}w_{x,i}
          +{\rm Ad}(e^{v_{x,i}})L_{a_i}h_i .                       \tag{10}
\]
The cited derivative is invertible for \(\max_i N_i|a_i|\le0.55\pi,\ b\|v\|_\infty\le1/200\), with
\[
     \|D_1\xi\|_2+\sqrt W |h|+\|w\|_2\le C\|Y\|_2 .
\]
This uses all constant tuples under that cap. In Fourier variables at \(v=0\) the Hermitian part of the gauge matrix after applying \(D_1^*\) dominates \(c|z|^2 I\), \(z_i=1-e^{2\pi{\rm i}k_i/N_i}\), by the separate angle bound in each direction. One need not assume that the constants commute.

For \(y=\|Y\|_\infty\) we claim
\[
   |h|+b^{-1}\|\xi\|_\infty\le C y,\qquad
          \|D_1\xi\|_\infty+\|w\|_\infty\le C\log(2b)\,y .          \tag{11}
\]
The preceding counting-norm estimate and ordinary Poincaré give \(|h|\le C y,\ \|\xi\|_2\le C b^3 y\). Write (10) as
\[
         D_1\xi+w=F,\qquad
   \|F\|_\infty\le C_1\left(y+b^{-1}\|\xi\|_\infty+
                                          b^{-1}\|w\|_\infty\right).
\]
Here \(F\) includes \((I-L_v)w\), using \(\|I-L_v\|\le|v|\), and all constant-link terms. Since \(D_1^*w=0\), \(\Delta\xi=D_1^*F\) for the ordinary scalar Laplacian on vertices. Two ordinary heat estimates are
\[
 \|\xi\|_\infty\le C r^{-2}\|\xi\|_2+C r\|F\|_\infty
                           \quad(1\le r\le b),\qquad
 \|D_1\xi\|_\infty\le C\log(2b)\|F\|_\infty .                       \tag{12}
\]
For the first use \(\xi=e^{-r^2\Delta}\xi+\int_0^{r^2}e^{-u\Delta}D_1^*F\,du\). The heat row second norm is \(O(r^{-2})\) by the four-dimensional Fourier sum and the first difference row first norm is \(O((1+u)^{-1/2})\) by shifting one forward Poisson count, as in YM-R315 Section 3. For the second integrate the two-difference heat kernel to infinity on the mean-zero modes. Its first norm through \(b^2\) is bounded by \(C/(1+u)\) by splitting the time. Above \(b^2\) one gains \(C e^{-c u/b^2}\) by splitting off a centered heat kernel and summing its nonconstant Fourier multipliers. These arguments work on both aspect ratios.

Take \(r=c_1 b\) with \(c_1>0\) sufficiently small. Substitution in the bound for \(F\), using also \(w=F-D_1\xi\), gives
\[
   \|F\|_\infty\le C_{c_1} y+
        \left(C_2c_1+C_3\log(2b)/b\right)\|F\|_\infty .
\]
First fix \(c_1\), then take \(b\) large, to absorb the last term. This proves (11).

Start at \(G=1,\ a=a^0,\ v=0\) and prescribe the lifted velocity for \(e^{\tau u_{x,i}}A_i^0\), \(0\le\tau\le1\). In (10) it is \(Y_{x,i}={\rm Ad}(G_x^{-1})u_{x,i}\). The smooth inverse in (10) defines an ordinary differential equation for \(G,a,v\) while the angle cap and the bound on \(b\|v\|_\infty\) for (10) hold strictly. The image follows the prescribed path by its velocity and initial value. The linear conditions on \(v\) are preserved. Integrating (11) gives
\[
                |a-a^0|\le C\delta,\qquad
                  \|v\|_\infty\le C\log(2b)\delta .
\]
By (7) both restrictions have a strict margin, so the finite-dimensional flow continues to one by compactness on the closure of this smaller set. In particular \(b\|v\|_\infty\to0\). The pairwise cross products in (8) imply \({\rm dist}(a^0,\mathcal C)\le C\sqrt{\delta/b}\) by projecting on the longest vector when it is longer than \(\sqrt{\delta/b}\), and using the zero tuple otherwise. Thus \(b\,{\rm dist}(a,\mathcal C)\to0\) as well. Undo the periodic frame and pin the resulting gauge at zero by a common right multiplication and the corresponding conjugation of \(a,v\). All norm restrictions and the slice are preserved. This proves the claimed probability of coverage.

### 4. One-to-one property on the maximum norm domain

Suppose two triples in the stated domain give identical fields. Write \(k_x=(g'_x)^{-1}g_x\). Then
\[
   k_x e^{v_{x,i}} A_i=e^{v'_{x,i}} A'_i k_{x+i},\qquad
                  |k_x A_i-A'_i k_{x+i}|\le2\epsilon/b .           \tag{13}
\]
As in YM-R314 (15), the Fourier estimate for these linear differences gives
\(\|\nabla k\|_2\le C\sqrt W\,\epsilon/b\).
Indeed after right multiplication by \(A_i^{-1}\) the orthogonal map \(p\mapsto A'_i p A_i^{-1}\) has eigenangles of magnitude at most \(1.1\pi/N_i\). On each nonzero component frequency the twisted difference dominates an absolute multiple of the ordinary difference. Sum the squared estimates over directions and frequencies. The mean \(\bar k=W^{-1}\sum k_x\) then satisfies
\[
  W^{-1/2}\|k-\bar k\|_2\le C\epsilon,\qquad |\bar k|\ge1/2
\]
by Poincaré and \(|k_x|=1\). There is also \(\|\nabla k\|_\infty\le C/b\) directly from (13) and the cap. If \(m=\max|k_x-\bar k|\) is positive then on a cube of radius \(c m b\) about a maximizing site the distance is at least \(m/2\). It has at least \(c'(m b)^4\) sites, also when the radius rounds down to zero. Hence \(m\le C\epsilon^{1/3}\).

Put \(Q=\bar k/|\bar k|\). The constant component of (13) gives \(|Q A_i Q^{-1}-A'_i|\le C\epsilon/b\). On the angle caps this implies \(|{\rm Ad}_Q a-a'|\le C\epsilon/b\) by the principal logarithm. In (13) subtract the corresponding constant expression at \(Q\) and use
\[
  |(k_x-Q) A_i-A'_i(k_x-Q)|\le C |k_x-Q|/b .
\]
This improves the gradient bound to \(b\|\nabla k\|_\infty\le C\epsilon^{1/3}\). Set
\(k_x Q^{-1}=P_x=\sqrt{1-|\eta_x|^2}+\eta_x\).
The imaginary \(\eta\) has mean zero and
\[
        \|\eta\|_\infty+b\|\nabla\eta\|_\infty\le C\epsilon^{1/3}.
\]

In ambient quaternion space compare the map
\(P_x e^{w_{x,i}}e^{c_i} P_{x+i}^{-1}\)
at \((\eta,{\rm Ad}_Q a,{\rm Ad}_Q v)\) and \((0,a',v')\). Equation (13) gives equality at these two points. Throughout the segment between them,
\[
 \|\eta\|_\infty+b\|\nabla\eta\|_\infty+
                   b\|w\|_\infty+b|c-a'|\le C\epsilon^{1/3}.
\]
At \((0,a',0)\) the derivative has uniform lower bound in the input norm
\(\|\nabla\dot\eta\|_2+\sqrt W|\dot c|+\|\dot w\|_2\)
by (10). Its change in ambient operator norm from there along the segment is at most \(C\epsilon^{1/3}\). For the \(w,c\) derivatives this follows by smoothness. For the gauge part write \(\zeta=P^{-1}\dot P\), a smooth matrix of \(\eta\) times \(\dot\eta\), equal to \(\dot\eta\) at zero. Then
\[
 \|\nabla(\zeta-\dot\eta)\|_2+b^{-1}\|\zeta-\dot\eta\|_2
     \le C\epsilon^{1/3}\|\nabla\dot\eta\|_2
\]
by the product difference rule and \(\|\dot\eta\|_2\le C b\|\nabla\dot\eta\|_2\). Stripping the two frames gives the variation \(\zeta_x B_{x,i}-B_{x,i}\zeta_{x+i}\) with \(B_{x,i}=e^{w_{x,i}}e^{c_i}\). Replacing \(B\) by \(A'\) costs at most \(C(\epsilon/b)\|\zeta\|_2\), and replacing \(\zeta\) by \(\dot\eta\) costs at most the preceding displayed bound times a constant since \(|A'_i-1|\le C/b\). Restoring the frames costs \(C\epsilon^{1/3}\|\nabla\dot\eta\|_2\) as well. This proves the change estimate.

Integrate the derivative along the segment and compare with this fixed invertible derivative. For sufficiently small \(\epsilon\) the two coordinates must coincide. Thus \(k_x=Q\) for all \(x\), and the pin gives \(Q=1\). In particular there is no extra condition on the unnormalized Euclidean norm of \(v\) in this injectivity argument.

### 5. The special cubic bound for Wilson faces

At constants \(a\in\mathcal A\), \(Q_a\) is comparable to \(D\) by YM-R314 Section 4, choosing \(\kappa\) sufficiently small. In more detail, at collinear constants the three transverse eigenvalues at nonzero ordinary frequency are \(|w|^2,|w|^2,|z^*w|^2/|z|^2\) per color weight, with \(|z^*w|\ge c|z|^2,\ |w|\le C|z|\). Here the twist was specified in YM-R162 Section 2. A nearest collinear projection preserves the angle cap. Moving by \(\kappa/b\) changes this Hessian by at most \(C(\kappa/b)|z|\) per frequency by YM-R314 (11), which can be absorbed in the lower bound. The changes of the fixed slice Hessian require no derivatives of a varying subspace.

The action at \(a=0\) is half the sum of squared quaternion face deviations. Its cubic term is a sum over translates of a bounded finite collection of trilinear expressions
\[
        \sum_x (d y)_{x,ij}\cdot B(u_{x+p,k},q_{x+p',k'}) ,
\]
symmetrized in the three inputs. Here \(d\) is the ordinary link curl and \(B\) a fixed bilinear map. This follows by pairing the linear term of each face product with its quadratic term. All offsets are fixed and bounded. In the terms with \(d\) on \(u\) or \(q\), Hölder gives an absolute bound by a constant times
\(\|y\|_\infty(\|\nabla u\|_2\|q\|_2+\|u\|_2\|\nabla q\|_2)\).
When \(d\) acts on \(y\), periodic summation by parts transfers its first differences to the bilinear product of translated entries. The discrete product rule gives exactly the same bound. The change of the cubic Taylor coefficients at constant \(a\) from those at zero is \(O(1/b)\) by smoothness, giving at most \(C b^{-1}\|y\|_\infty\|u\|_2\|q\|_2\). Apply ordinary Poincaré on the slice to the two variable entries. This proves (3).

Taylor expand the Hessian of \(S_a\) at zero. The linear part uses (3) with \(y=v\), costing \(C\epsilon\) in the form norm of \(D\). The rest is bounded as a quadratic form by \(C\|v\|_\infty^2\|u\|_2^2\), by bounded incidence and bounded fourth derivatives, hence by \(C\epsilon^2\langle u,Du\rangle\). With small fixed \(\epsilon\) this proves the action assertion of (2). A generic local cubic estimated without summation by parts would only give \(C b^2\|v\|_\infty\) in this argument.

### 6. The Jacobian and its first four derivatives

For the determinant of (1), replace the pinned gauge tangent by its mean-zero part \(\xi\). As in YM-R314 Section 3 this introduces \(W^{-3/2}\). In one color the pinned-to-mean-zero Gram determinant is \(1/W\). The missing constant gauge direction is absorbed by simultaneous infinitesimal conjugation of \(a\) and \(v\), a triangular shear preserving their linear constraints. Thus \(J\) is this factor times the absolute determinant of (10) with the mean-zero input in the ordinary counting metric. For derivative bounds only, give \(\xi\) the metric \(\|D_1\xi\|_2\). The resulting matrix \(M(a,v)\) changes the determinant by a factor independent of \(a,v\). Its inverse has bounded operator norm by (10).

All scalar output rows of \(\partial_v^j M[x_1,\ldots,x_j]\) on link \(e\) have Euclidean row norm bounded by
\[
                         C_j\prod_{l=1}^j |x_l(e)| .
\]
Indeed in (10) the input evaluations of \(w\) and \(h\) are bounded by their norms and a mean-zero vertex evaluation has uniformly bounded norm in the \(D_1\) metric. The latter follows from the diagonal of \(\Delta^{-1}\), bounded in four dimensions by summing \(C b^2/|k|^2\) over nonzero centered frequencies and dividing by \(W\). The derivatives of the elementary rotations and differentials are uniformly bounded. The same rows satisfy the bound with changed constant after multiplying on the right by \(M^{-1}\). For a whole matrix factor
\[
            B_j=(\partial_v^j M[x_1,\ldots,x_j]) M^{-1}
\]
the operator norm is at most \(C_j b\prod_l\|x_l\|_\infty\) by (10) and the vertex Poincaré inequality. The Hilbert–Schmidt norm is at most \(C_j\|x_1\|_2\prod_{l>1}\|x_l\|_\infty\) by the row bound.

The \(k\)-th derivative of \(\log|\det M|\) is a bounded finite sum for fixed \(k\) of traces of products of \(B_j\)'s, with the \(k\) inputs partitioned among the factors. This follows by differentiating \({\rm Tr}(M' M^{-1})\). If \(u,q\) from (4) enter distinct factors, take those two in Hilbert–Schmidt norm and the other at most \(k-2\) in operator norm. If they enter one factor, cycle it to the front and bound the trace by the sum of its row norms times the product of the remaining at most \(k-2\) operator norms. The row sum costs at most \(C\|u\|_2\|q\|_2\) times the other maximum norms in that factor by Cauchy. This proves (4), hence also the Jacobian assertion in (2). The determinant in mean-zero coordinates is translation invariant even at nonconstant \(v\). At \(v=0\) the first derivative of either scalar functional on the slice annihilates \(v\), since the average of its translates is zero.

### 7. Scope of the integral comparison

Let \(c_H=(2\pi^2)^{-1}\) be probability Haar density in the ordinary metric. With \(da\) ordinary Lebesgue volume in dimension twelve, write
\[
 I_{\rm chart}=c_H^{3W+1} W^6
       \int_{\mathcal A}\int_{\mathcal B}
                       e^{-tS_a(v)}J(a,v)\,dv\,da .
\]
The power of \(c_H\) counts \(4W\) output links and \(W-1\) gauge coordinates. The common constants have the scaled metric from (1). By injectivity, integration over this image is exactly \(I_{\rm chart}\). Translation of a wrapping sign pattern preserves Haar and every face price. By (7) and the union bound over these sixteen images,
\[
        I_{\rm chart}\le I_N(t)
         \le \frac{16}{1-O_{\alpha,B}(t^{-B})}\,I_{\rm chart}.      \tag{14}
\]
Only a constant comparison follows in this unweighted use of the signs. The same event provided the gauge for the entire box. No small probability was multiplied by the full unnormalized partition volume when passing to the chart.

## Not done / not checked

GAP: The local strip proof uses YM-R312 as a provisional input, including its replicated projection estimate, inverse coefficients and changes of frame. The maximum norm chart does not include every field or handle a prescribed tilt of the law. Its probability estimate concerns the original periodic measure only. The control of the extensive transverse integral and of the noncommuting angular background requires further arguments. There is no physical seed or mass-gap conclusion.

## Resume here

Check the periodic adaptation of the replicated tail (6), the two uses of whole-run swaps leading to (9), the absorption in (12), the uniform injectivity after (13) and the summation by parts for (3). For the transverse integral retain the same mean-zero slice and use (2)–(4) at each fixed constant tuple.
