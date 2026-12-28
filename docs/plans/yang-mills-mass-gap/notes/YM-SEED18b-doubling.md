# YM-SEED18b. A Wilson doubling with its leading coefficient

## Result

Use the precise Y wall grid, the one simultaneous noisy-hole history and the normalized integrated prediction \(W_h\) of SEED18 at de40f118f. Keep the label \(C(Y)\) and take \(T=\infty\). Fix any integer \(b\ge2\), independent of H. For even H tending to infinity take the SEED15 window
\[
     R=H^{10},\qquad S=H^9,\qquad s\ge(10R)^4,\qquad
                                     \beta\ge(10R)^{80}.            \tag{1}
\]
There is a computable coefficient \(\mathcal A\asymp_b s^3\), defined in (6) below, the **same** at every separation, such that uniformly for integers \(4\le h\le H\)
\[
 \begin{split}
       W_h&=\frac{\pi^2}{240}\,\mathcal A h^{-4}
                                      [1+O_b(1/h)],\\
       W_h-W_{h+1}&=\frac{\pi^2}{60}\,\mathcal A h^{-5}
                                      [1+O_b(1/h)]\qquad(h<H).
 \end{split}                                                        \tag{2}
\]
In particular, at the last doubling within this window,
\[
     \frac{W_{H/2}-W_H}{W_{H/2}}=\frac{15}{16}+O_b(H^{-1}).         \tag{3}
\]
The supremum of the constrained Wilson divergence witnesses in SEED18 (6) is this actual loss before division by \(W_{H/2}\). It exceeds \(7W_{H/2}/8\) for sufficiently large H. The statement is about the complete trial space. It does not give the value of a particular finite Wilson trial.

For precision, the separate unprojected color bound of SEED18 §4 uses \(F_h\) paired with a full conditional score. Its coefficients can depend on links outside the active class, including hidden links. Such a coefficient need not be an admissible marginal field in (5) there. The direct score projection proof of (11) there uses conditioning on those links. The weaker coefficients conditioned only on \(\mathcal D\) and the inactive R links do fit (5) up to approximation. A single completion pairing the raw V with its own full divergence would still give zero.

## Labels

**Conjectured** pending independent review. **Source-claims** for SEED15 (6) with its cited Wilson inputs and SEED18 (2),(6). A parallel same-family derivation contributed the reflection and Fourier commutator calculation. No runs.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
git show de40f118f:"$N/YM-SEED18-ibp.md" | grep -n '^###'
git show de40f118f:"$N/YM-SEED15-walls.md" | grep -n '^###'
git show de40f118f:"$N/YM-SEED14-late.md" | grep -n '^###'
~~~

### 1. Comparing the same Wilson directions at all widths

In the \(4s,8s,8s,8s\) unselected periodic Wilson law use the one-anchor skin \(Y=\partial_j,\ j=\lceil3s/4\rceil\) and \(R_h=\partial_{j-h}\). The physical X is at \(\lfloor s/4\rfloor\). Use the original SEED14 early prefix B on Y, whose late lists are the non-wall horizontal links and the terminal jumps of retained b-cells. All normal spikes are early. By the simultaneous Gaussian identity of SEED18
\[
 W_h=I(Y;R_h\mid B,C)=I(Y;R_h\mid B)-I(C;R_h\mid B).
\]
The subtracted term is bounded by the fixed alphabet entropy of C. This is an identity on the original coarse reading. For the first term use SEED15 (6) in the inward orientation before its opposite-label subtraction. Thus
\[
           W_h=\sum_{\rm tiles} n(h)+O(s^3 H^{-6}+1).               \tag{4}
\]
The remaining calculation concerns one open comparison tile at a time. No change is made to the Wilson measure.

Use the scalar plane notation of SEED15 §2. The open R-vertex tangent grid has \(k_i=\pi n_i/R\), \(0\le n_i<R\), active edge components for \(n_i>0\), transverse projection \(\Pi\), \(r^2=\sum_i4\sin^2(k_i/2)\), \(\omega=2\operatorname{arsinh}(r/2)\), \(f=2\sinh\omega\). Set
\[
 L=f\Pi,\quad S_h=\frac{f\Pi}{e^{2h\omega}-1},\quad
 Q=J^*LJ,\quad M=JQ^{-1}J^* ,
\]
with zero on absent modes. Here J injects the initial hole list for the whole tile. By SEED15 (5)
\[
 n(h)=\tfrac32\log\det(I+A_h),\qquad
                A_h=Q^{-1/2}J^*S_h J Q^{-1/2}.
\]
SEED14 (6) gives \(Q\succeq c_b I\) with \(c_b>0\) depending only on b. Also \(\|S_h\|\le C_0/h\), so \(\|A_h\|\le C_b/h\). Both \(A_h\) and \(A_h-A_{h+1}\) are positive semidefinite. Integrate the log determinant derivative on the segment from zero to \(A_h\), and on the segment from \(A_{h+1}\) to \(A_h\), respectively. In both cases the inverse factor lies between \((1+C_b/h)^{-1}I\) and I. This yields
\[
 \begin{split}
 n(h)&=\tfrac32\operatorname{tr}(M S_h)[1+O_b(1/h)],\\
 n(h)-n(h+1)&=\tfrac32\operatorname{tr}[M(S_h-S_{h+1})]
                                                 [1+O_b(1/h)] .   \tag{5}
 \end{split}
\]
Taking the difference inside the trace is necessary for the one-step coefficient.

### 2. Reflection and the static coefficient

Double each tangential direction to a periodic grid with \(2R\) vertices. Reflect vertices by \(x_i\mapsto-1-x_i\). On positive edges the reflection in the edge direction changes the sign and sends that anchor component to \(-2-x_i\). Other components transform by the vertex reflection. Invariant fields vanish on the two fixed seam edges in their own direction. Even vertex reflection and signed edge reflection, with the common normalization \(1/\sqrt8\), identify the open complex of vertices and tangent edges isometrically with the invariant one on the double. They intertwine gradients, and the vertex cosines and edge sines are the invariant product modes. Equivalently one can check the gradient by taking forward differences across the reflected copies, including the zero seam differences.

On the double use momenta \(k_i=\pi n_i/R\) modulo \(2\pi\) and the positive-anchor symbol \(g_i=e^{ik_i}-1\). The full edge symbol is
\(\widetilde L(k)=f(k)(I-gg^*/r^2)\) off zero and zero at zero. Use the same convention for \(\widetilde S_h\). These operators commute with all the signed reflections and restrict to the open operators above. For instance the scalar multiplier acts separately on each edge component by the component Laplacian, and the gradient image and its orthogonal complement are invariant. There is no nonzero invariant constant vector.

Extend the holes to their eight reflected copies. Write tildes for the resulting injection and compressed matrices. On **all** these coordinates,
\(\widetilde Q\succeq c_b I\).
Indeed \(f=\sqrt{r^2(4+r^2)}\ge r^2\), so its transverse form dominates the squared tangent curl. The vertical face proof of SEED14 (6) applies in each reflected cell to an arbitrary field supported in its holes. Reversing a cell exchanges top and bottom if necessary. No wall or seam edge belongs to the holes. Summing those disjoint face costs proves the floor without assuming reflection symmetry. Hence \(\widetilde M\) is a bounded operator with norm at most \(C_b\). The reflection actions preserve the hole set, so compression, inversion there and extension by zero commute with the group. Its invariant restriction is M.

Let C here denote the three-column isometry of normalized constant edge fields on the double, unrelated to the label \(C(Y)\). Define one static number per tile and their sum by
\[
       a_{\rm tile}=\operatorname{tr}(C^*\widetilde M C),\qquad
                  \mathcal A= R^3\sum_{\rm tiles} a_{\rm tile}.     \tag{6}
\]
The upper bound \(a_{\rm tile}\le C_b\) follows from the floor. For the lower bound \(\widetilde Q\preceq16I\) by the multiplier, and \(\operatorname{tr}(C^*\widetilde J\widetilde J^* C)\) equals the number of holes in one tile divided by \(R^3\). The count per complete cell is \(2b^3-3b^2+1>0\). Retained b-cells fill a fraction tending to one of the tile volume, since \(S/R=1/H\) and boundary rounding costs \(O_b(1/R)\). Thus \(a_{\rm tile}\ge c_b\) uniformly for large H. The tile count in SEED15 gives \(\mathcal A\asymp_b s^3\). The constant edge vectors are probes of the inverse on the holes. They are not added as modes of the open field.

### 3. The trace on the invariant sector

Let \(U_k\) multiply all positive-anchor entries by \(e^{ik\cdot x}\). The symbol \(\widetilde L(k)\) is Lipschitz on the frequency torus. Near zero the projector has derivative \(O(1/r)\) and its coefficient vanishes linearly, so the product extends continuously with bounded derivatives off zero. The Fourier shift and the compressed inverse identity give
\[
 \|[\widetilde L,U_k]\|\le C_0 |k|,\qquad
 [\widetilde M,U_k]=\widetilde M[U_k,\widetilde L]\widetilde M ,
\]
because \(U_k\) preserves the coordinate subspace of the holes. Here \(|k|\) takes shortest coordinate representatives. With \(A=C^*\widetilde M C\), uniformly in the two momenta,
\[
 C^*U_{k'}^*\widetilde M U_k C
        = C^* U_{k-k'}\widetilde M C+O_b(|k|).                       \tag{7}
\]
The matrix A is diagonal since each coordinate reflection reverses just its own constant edge component.

Write \(s_h(k)=f(k)/(e^{2h\omega(k)}-1)\) away from zero, and take \(s_h(0)=0\). For \(q=0,1\) let \(s_{h,0}=s_h,\ s_{h,1}=s_h-s_{h+1}\), and let \(S_{h,q}\) be the corresponding transverse operators. With \(k\ne0\) one has
\[
     0\le s_{h,q}(k)\le C_0 h^{-1-q} e^{-c h |k|}.
\]
For \(q=1\) integrate the negative h derivative over one step. The apparent singularity at small k cancels against \(f\omega=O(r^2)\) in the derivative. The open trace is
\[
 \operatorname{tr}(M S_{h,q})
  =\tfrac18\sum_{\gamma}
                \operatorname{tr}(\gamma\widetilde M\widetilde S_{h,q}),
                                                                    \tag{8}
\]
where \(\gamma\) runs over the eight reflections including identity. In Fourier space each reflection maps an index to the corresponding coordinate sign changes \(k'\), with a diagonal unitary matrix of phases and signs on the components. The trace in (8) thus uses the matrices in (7), contracted with bounded matrices and multiplied by \(s_{h,q}\). The error \(O_b(|k|)\) in (7), summed by radial shells, contributes \(O_b(R^3 h^{-5-q})\). For the identity, symmetry of the momentum grid under coordinate permutation and diagonality of A give the leading term
\[
               \tfrac23 a_{\rm tile}\sum_k s_{h,q}(k)
\]
before division by eight. In fact the three diagonal weights \(1-|g_i|^2/r^2\) sum to two off zero.

For a nonidentity reflection that changes m coordinates put
\(B_l=C^*U_l\widetilde M C\). Parseval on the three shifted constant columns gives
\(\sum_l\|B_l\|_{\rm HS}^2=\|\widetilde M C\|_{\rm HS}^2\le C_b\).
In the shell \(j-1\le h|k|<j\) there are at most \(C_0(1+jR/h)^3\) indices. Any given \(l=k-k'\) occurs at most \(C_0(1+jR/h)^{3-m}\) times, since each flipped coordinate solves a doubling equation with at most two solutions on the discrete circle. Cauchy bounds the sum of the norms of the matrices there by \(C_b(1+jR/h)^{3-m/2}\). The multiplier estimate and \(h\le R\) therefore bound the nonidentity main terms in (8) by
\(C_b h^{-1-q}(R/h)^{5/2}\).
This step does not assume translation invariance of the hole pattern.

### 4. The scalar sums and the Wilson error

On the doubled grid, for \(4\le h\le R\),
\[
 \sum_k s_{h,q}(k)
     =\frac{\pi^2}{30}\,4^q R^3 h^{-4-q}
                         [1+O(h/R+h^{-1})],\qquad q=0,1.             \tag{9}
\]
Here are details to resolve the one-step normalization. First sum \(s_h\) and, separately, the multiplier \(-\partial_h s_h\) at nonzero frequencies. For either one extend its radial value continuously at zero just for quadrature. Its gradient away from zero is bounded by \(C_0 h^{-q}e^{-c h|k|}\), with q equal to zero or one, respectively. Indeed write \(s_h=h^{-1}(\sinh\omega/\omega)g(h\omega)\) with \(g(z)=2z/(e^{2z}-1)\), and use \(g(z)-zg'(z)\) for the negative derivative. The scalar functions and their first derivatives have exponential bounds on the nonnegative ray. On mesh \(\pi/R\) the cellwise first-derivative error and omission of the zero value cost a relative \(O(h/R)\). More explicitly the sum of the cell suprema of the exponential bound is \(O((R/h)^3)\), and the omitted value is \(O(h^{-1-q})\).

Replacing \(\omega\) by \(|k|\) and \(\sinh\omega/\omega\) by one costs a relative \(O(h^{-2})\) in the integral by the cubic dispersion error and quadratic amplitude error. Extending to all space costs exponentially little. The radial integral is
\[
 \int_{\mathbb R^3}\frac{2|k|}{e^{2h|k|}-1}
            \frac{d^3k}{(2\pi)^3}=\frac{\pi^2}{240 h^4}.
\]
Expand in positive exponentials and sum \(n^{-4}\). Its negative derivative is four times this number divided by h. Multiply by \((2R)^3\). For \(q=1\) integrate that derivative calculation from h to \(h+1\), with the leading term changing by a relative \(O(1/h)\). For \(h=R\) this uses the same cell estimates up to \(R+1\), since \(1+(R/t)^3=O((R/t)^3)\) for \(t\le 2R\). This proves (9) on the required range.

Substitute in (8) and (5). The leading multiplier is
\((3/2)(1/8)(2/3)(\pi^2/30)=\pi^2/240\).
For the tile level and its one-step difference the relative errors are
\(O_b(1/h+\sqrt{h/R})\). Sum over tiles with the same static weights (6). The cost in (4) can be paid twice for a difference. Relative to \(s^3 h^{-4-q}\), its size is at most
\[
                  C_b h^{4+q}(H^{-6}+s^{-3})=O_b(1/h)
                       \quad(4\le h\le H,\ q=0,1).
\]
Also \(\sqrt{h/R}\le1/h\) in this window. This proves (2) and (3), including both the true coarse-label correction and the original transverse multiplicity.

## Not done / not checked

**GAP:** The Gaussian leading ratio \(1/16\) leaves a strict margin relative to \(1/8\) at the indicated Wilson doubling. The calculation does not cover an annulus from H to \(2H\) under (1). Even where larger windows are available on the same torus, changing the tile size can change the prefix and the projected direction. The product argument of SEED18 must keep them fixed. In particular the leading power does not prove a mass gap.

At fixed physical size use \(s=\lceil L_{\rm phys}/a_{\rm mesh}\rceil\) at the actual coupling and exact issued fit, in the given cutoff and outer return order. The material missing input is propagation through the later annuli on these same indices. The other SEED16 (15) terms and other masks are also open.

## Resume here

For fixed b the matrix in (6) measures how much of a slowly varying forcing can move the late links with all walls held fixed. A possible test beyond the comparison window is to use this inverse to select a field for SEED18 (8), then estimate its divergence and score-response costs under the actual posterior. The two quantities require a common color frame and the same history.
