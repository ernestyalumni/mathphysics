# YM-SEED71qvzxnd. Patching Wilson frames by local curl potentials

## Result

Use unit quaternions for \(SU(2)\) and the chord distance. Write \(d_0 f(x,i)=f(x)-f(x+i)\), \(d_1\) for its exterior difference on links, \(d_1^*\) for the adjoint on antisymmetric faces. A face potential B gives a link array \(d_1^* B\), with zero divergence and zero mean on a torus. All logarithms use the principal branch.

Let \(L=\log t\), \(t\to\infty\), \(\lambda=t^{-1/2}\), and let \(1\ll D\ll b\) be integer widths, bounded by fixed powers of t and growing by powers. Write \(\lesssim_L\) for a bound allowing fixed powers of L. Assume \(b/D\) also grows by a power. On a periodic four-dimensional array \(U\) with \(b\le N_i\le 2b\) take
\[
            n=\lceil128b/D\rceil,\qquad H_i=N_i/n,\qquad
               \xi_c=(H_i c_i)_i,\quad c\in(\mathbb Z/n)^4.
\]
Use separate lifts at each center, reducing modulo the fine periods only for site and link labels. Take cubes of side D centered to the nearest site to \(\xi_c\). Ties can use the lower integer. Each lifted cube has a local gauge \(p_c(x)\) satisfying
\[
 \begin{aligned}
     p_c(x) U_{x,i} p_c(x+i)^{-1}
             &= e^{(d_1^*B_c)_{x,i}} A_{c,i}
                                        +O_L(\lambda/D),\\
     \|B_c\|_\infty&\le C\lambda L,\qquad
     |A_{c,i}-1|\le C/D,\qquad
     |A_{c,i}A_{c,j}-A_{c,j}A_{c,i}|\lesssim_L X .
 \end{aligned}                                                     \tag{1}
\]
The \(B_c\) are imaginary quaternion arrays. The equations need only hold away from a fixed number of outer lattice layers. The \(A_{c,i}\) are constant on the individual cubes and may vary from cube to cube. Put
\[
         \delta=\lambda/D+DX,\qquad \eta=D\delta,\qquad
                 \omega=n\delta .
\]
Assume \(n^2\eta=O(t^{-\nu})\) for a fixed \(\nu>0\).

Then for some choice of wrapping signs, there is a periodic representation
\[
 \begin{gathered}
  U'_{x,i}=g_x e^{v_{x,i}} e^{a_i} g_{x+i}^{-1},\qquad
  g_0=1,\quad d_0^*v=0,\quad\sum_x v_{x,i}=0,\\
  \max_i N_i|a_i|\le .54\pi,\qquad b\,{\rm dist}(a,\mathcal C)=o(1),\\
  v=d_1^*T+w,\qquad \|T\|_\infty\le C'\lambda L,\qquad
                            \|w\|_\infty\lesssim_L\omega .           \tag{2}
\end{gathered}
\]

Here \(U'\) includes the signs and \(\mathcal C\) is the cone of collinear tuples of imaginary quaternions. Constants depend on the uniform hypotheses only. The useful case \(X=\lambda/D^2\) allows \(b/D\) as large as \(t^{1/4-\nu'}\) for any fixed \(\nu'>0\).

**Conjectured**, pending paper review. The argument is deterministic. Its **Source-claims** are the cutoff Hodge estimate in SEED71qvzxnb (4), the ordered grid interpolation of R351 (7) in the form R379 §2, and the multiplier bounds for the constant-background inverse in SEED71qvzxmc §4. It uses no smallness of a typical winding of the fine links.

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
git ls-tree -r --name-only 3a9a93fca "$N" | grep -E '/YM-(R(351|373|379)-|SEED71qvzx(mc|nb)-)'
~~~

### 1. Transitions and coarse edges

Set \(z_c\) equal to the rounded center and apply the ordered peel
\[
 Q_c(x)=\prod_i A_{c,i}^{x_i-z_{c,i}},\qquad l_c(x)=Q_c(x)p_c(x).
\]
This gives
\[
 l_c(x)U_{x,i} l_c(x+i)^{-1}
    =e^{u_{c,x,i}}+O_L(\delta),\qquad
 u_{c,x,i}=\operatorname{Ad}(Q_c(x))(d_1^* B_c)_{x,i}.
\]
Moving a single angle through \(O(D)\) factors costs \(O_L(DX)\), including negative powers. Since \(\|\nabla Q_c\|_\infty\le C/D\), moving its adjoint inside \(d_1^*\) costs \(O_L(\lambda/D)\).

For two centers within four coarse steps per coordinate, set \(k(x)=l_c(x)l_{c'}(x)^{-1}\) in their common interior. On any fixed fractional shrink of this rectangle,
\[
                 \|\nabla k\|_\infty\lesssim_L\delta .              \tag{3}
\]
Here the peels need not have the same origin. To see this, the exact matching gives \(k_x=e^{u_{c,x,i}}k_{x+i}e^{-u_{c',x,i}}+O_L(\delta)\). Integrate the derivative of the simultaneous exponential path. Its increment differs from \(u_c k_{x+i}-k_{x+i}u_{c'}\) by at most \(C\lambda L\) times the norm of that expression. That norm in turn is \(O(|k_x-k_{x+i}|)+O_L(\delta)\). By the discrete product rule,
\[
       d_0 k=d_1^*\widetilde B+
                   O_L(\delta+\lambda\|\nabla k\|_\infty),
            \qquad \|\widetilde B\|_\infty\le C\lambda L .
\]
For instance use \((\operatorname{Ad}Q_c) B_c\) times k on the right, minus k times \((\operatorname{Ad}Q_{c'})B_{c'}\), at the face base. Apply the cutoff Hodge bound to this closed field as in SEED71qvzxnb (4).
Use a fixed number of nested shrinks with \((C\lambda L^C)^j=o(\lambda/D)\) at the last step. This proves (3) starting from the bound 2. Thus the transition changes by \(O_L(\eta)\) over the portion used below.

On the coarse torus put
\[
                   W_{c,i}=l_c(z_c) l_{c+i}(z_c)^{-1}.
\]
For any coarse unit square, evaluate all four transitions instead at its first center. All arguments are in interior overlaps by the choice of n. The product there telescopes to one, so each plaquette of W has chord \(O_L(\eta)\). A coordinate rectangle of sides bounded by q has chord at most \(O_L(q^2\eta)\) by tiling, also on the periodic lift.

We may sign all wrap bonds of W in any subset of the axes. Use the same signs on the wrap bonds of U. Indeed on each fine cube, a center sign cocycle is a site change. Multiply \(l_c(x)\) by the sign from the rounded center to x, equal to one at the center. Then the peeled equations are unchanged for the signed field. For neighboring centers the two site changes on the overlap have ratio equal to the sign along the lifted center segment, exactly the coarse wrap sign. This includes the centers whose rounded coordinates are zero. Transitions with reversed direction use inverses. From now on take these changes to make the four coarse handles \(P_i\), based at zero, have principal angles at most \(\pi/2\). Write
\[
          a_i^0=N_i^{-1}\log P_i,\qquad C_i=e^{H_i a_i^0}.
\]
Each full central rectangle bounds the commutator of the handles. The sinc bounds on this angle cap imply
\[
    |a_i^0\times a_j^0|\lesssim_L n^2\eta/b^2,\qquad
                 b\,{\rm dist}(a^0,\mathcal C)\lesssim_L n\sqrt{\eta}.
                                                                    \tag{4}
\]
For the second estimate project onto the longest vector of the rescaled tuple unless all are \(O_L(n\sqrt\eta)\), in which case compare to zero. In particular the constant links C have rectangular chord \(O_L(q^2\eta)\) at side at most q.

### 2. Alignment on the coarse torus

There are periodic unit quaternions \(R_c\) with
\[
                  |R_c W_{c,i} R_{c+i}^{-1}-C_i|\lesssim_L n\eta .
                                                                    \tag{5}
\]
Here a bound of order \(n^2\eta\) on individual links would lose an extra factor n in the final error. Use the periodic grids of R351 and R379 §2 at periods n, comparing W with C. The level-zero frames match the four handles since \(C_i^n=P_i\). At refinement level j the scale is \(q_j=2n/2^j\) through \(j=\lceil\log_2(2n)\rceil\), with distinct sites \(\lfloor k n /2^j\rfloor\) along each axis. Every nonempty parent length is comparable to \(q_j\). Set \(d_j\) to the maximum mismatch divided by length along parent segments at this level.

More explicitly transport the frame at a parent corner y to the child point z as \(C_{yz}^{-1} R_y W_{yz}\), with signed runs in fixed axis order. Interpolate the corner values by multilinear weights and normalize. The prescription agrees on shared faces. For any child edge the error from moving that edge to its proper run costs \(O_L(q_j^2\eta)\) by at most four coordinate swaps in each field. A pair of neighboring corner values at the same child point, with parent separation l in that direction, differ by at most \(l d_j+O_L(q_j^2\eta)\) by the same exchanges. For a child step of length h the paired weights change by \(h/l\) times their common transverse weight, and \(h\asymp q_j\). Thus the coefficient of \(d_j\) after division by h is one. The squared norm lost by averaging the unit corner values is at most half their maximum squared distance, which uses at most four such pairs. Normalizing increases any chord by a factor at most the inverse smaller length. Consequently, with \(\eta_1=C L^C\eta\),
\[
          d_0=0,\qquad
          d_{j+1}\le
         \frac{d_j+q_j\eta_1}{1-C q_j^2(d_j+q_j\eta_1)^2}.
\]
Under \(d_j\le10n\eta_1\) the product of the inverse denominators through this stage is at most \(\exp(C'n^4\eta_1^2)=1+o(1)\). Since \(\sum q_j\le4n\), induction proves (5). This step uses the coarse connections only, including the period identifications. No interpolation of the underlying raw field occurs here.

### 3. Patching on the fine torus

In lifted coordinates put
\[
    S_c(x)=\prod_i e^{-(x_i-\xi_{c,i})a_i^0},\qquad
       F_c(x)=S_c(x) R_c l_c(x),\qquad A_i^0=e^{a_i^0}.
\]
It matters that \(\xi_c\) uses the unrounded real coordinates. Inside \(|x_i-\xi_{c,i}|\le4H_i\), (4) bounds a pairwise interchange of runs of lengths \(O(D)\) by \(O_L(D^2 n^2\eta/b^2)=O_L(\eta)\). Interchanging one step with a whole run costs \(O_L(\delta)\). These estimates follow from the quaternion commutator formula even for nonintegral lengths. Thus
\[
  S_{c+i}(x)=S_c(x) C_i+O_L(\eta),\qquad
            S_c(x) S_c(x+i)^{-1}=A_i^0+O_L(\delta).
                                                                    \tag{6}
\]
For the first formula use the adjacent lift, also at a wrap. Equations (3),(5),(6) imply on neighboring overlaps
\[
 \begin{aligned}
      D_{cc'}(x)&=F_c(x)F_{c'}(x)^{-1}=1+O_L(n\eta),\\
      \|\nabla D_{cc'}\|_\infty&\lesssim_L\delta .
 \end{aligned}                                                     \tag{7}
\]
Indeed the first follows by substituting W at \(z_c\), with error \(O_L(\eta)\) plus the mismatch (5). For the second, shift x by one fine step. The middle transition \(l_c l_{c'}^{-1}\) costs \(O_L(\delta)\), and both outer rotations change by multiplication on the left by the same \((A_i^0)^{-1}\) up to \(O_L(\delta)\).
The resulting conjugation costs \(O_L(n\eta/b)=O_L(\delta)\). For centers within three grid steps in each coordinate, telescope the same estimates through at most twelve neighboring centers, moving one coordinate at a time in the minimal common lifted box. All intermediate evaluations stay on interior overlaps when x is within three spacings of the two centers.

Use the periodic tensor tent weights
\[
       \sigma_c(x)=\prod_i (1-|x_i-\xi_{c,i}|/H_i)_+,\qquad
       G(x)=\frac{\sum_c\sigma_c(x)F_c(x)}
                         {|\sum_c\sigma_c(x)F_c(x)|}.
\]
They sum to one, have bounded overlap and first differences \(O(1/D)\). On each support, enlarged by two fine steps, (7) gives
\[
       L_c=G F_c^{-1}=1+O_L(n\eta),\qquad
                          \|\nabla L_c\|_\infty\lesssim_L\omega .    \tag{8}
\]
For the derivative, multiply the sum on the right by \(F_c^{-1}\) before differencing. Derivatives on the weights sum to zero and cost \(O_L(n\eta/D)=O_L(\omega)\) against the deviations from identity. Normalization is Lipschitz since the length is at least half.

Now write \(e^{u_{x,i}}=G(x)U'_{x,i}G(x+i)^{-1}(A_i^0)^{-1}\). In a support of c, let \(J_c(x)=L_c(x) S_c(x)R_c Q_c(x)\), including only the displayed rotations. By (6),(8) the logarithm exists and
\[
    u_{x,i}=\operatorname{Ad}(J_c(x))(d_1^* B_c)_{x,i}
                                      +O_L(\omega).
\]
In fact the right factor after exact conjugation of the local exponential is
\(L_c(x) A_i^0 L_c(x+i)^{-1}(A_i^0)^{-1}+O_L(\delta)\) in chord. Its deviation is \(O_L(\omega+n\eta/b)\). This is why no quadratic error in \(d_1^*B_c\) has been included. Average these identities at the link base. Since \(\|\nabla J_c\|_\infty\lesssim_L 1/D+\omega\), use the discrete product rule once more to obtain
\[
 \begin{gathered}
       T_0=\sum_c \sigma_c\operatorname{Ad}(J_c) B_c,\qquad
       u=d_1^* T_0+E,\quad \|T_0\|_\infty\le C\lambda L,\quad
                   \|E\|_\infty\lesssim_L\omega .                  \tag{9}
 \end{gathered}
\]
Here the multipliers on faces are evaluated at the face base and extended by zero beyond the patches. The extra error is \(O_L(\lambda(1/D+\omega))\). No global choice between gauges was imposed on the separate cubes.

### 4. Continuation in the potential and the residual

For a zero-mean site field k, constant tuple h, and mean-zero co-closed w write
\[
 q_{x,i}=k_x-\operatorname{Ad}(A_i^0) k_{x+i},\qquad
                   \mathcal M(k,w,h)_{x,i}=q_{x,i}+w_{x,i}+h_i .
\]
This is an isomorphism with
\[
 \|\nabla k\|_\infty+\|k\|_\infty/b+\|w\|_\infty+|h|
                   \le C L\|\mathcal M(k,w,h)\|_\infty.            \tag{10}
\]
For completeness on each nonzero frequency write \(\sigma_i=1-e^{\mathrm i p_i}\), \(H_i(p)=I-e^{\mathrm i p_i}\operatorname{Ad}(A_i^0)\). The inverse symbol on k is \((\sigma^* H)^{-1}\sigma^*\). The perturbation to \(\sum|\sigma_i|^2I\) in this inverse denominator is bounded by
\[
 \sum_i |\sigma_i|\,2|a_i^0|\le(\pi/4)\sum_i |\sigma_i|^2
\]
since \(|\sigma_i|\ge4/N_i\) when nonzero. The w multiplier is \(I-H(\sigma^* H)^{-1}\sigma^*\). Smooth shells of radius s contribute \(C/s\) to the maximum-norm estimate for k and C for the other two multipliers, including differences of k. This follows by the derivative bounds and summation by parts of SEED71qvzxmc §4 away from \(O(1/b)\). The bounded number of lowest frequencies use the symbol estimates alone, and h is the mean. Sum the shells to obtain (10), without any frequency threshold condition.

Seek \(T,k,w,h\) with \(v=d_1^*T+w\) and
\[
              u_{x,i}=\log(e^{k_x}e^{v_{x,i}}e^{h_i}e^{-k_x+q_{x,i}}).
\]
Let \(\mathcal N\) denote the right side minus \(d_1^*T+\mathcal M(k,w,h)\). Fix \(Z=\omega L^J\) with J large enough that \(C L\|E\|_\infty\le Z/3\), and a closed convex domain where the left side of (10) is at most Z, \(\|T\|_\infty\le2 C_0\lambda L\), \(C_0\ge1\) the constant in (9). Here \(bZ\to0\) by a power.

At \(q=h=0\) the logarithm equals \(\operatorname{Ad}(e^{k_x})v_{x,i}\) exactly. Vary q,h at fixed \(k_x,v_{x,i}\) from zero. Their first derivatives differ from identity by \(O(|k_x|+|v_{x,i}|+|q_{x,i}|+|h_i|)\) on the segment by smoothness. Set \(A_x=\operatorname{Ad}(e^{k_x})-I\). Then
\[
 \mathcal N_{x,i}=A_x(d_1^*T)_{x,i}
                           +O(Z(bZ+\lambda L)),\qquad
       \|\mathcal N-d_1^*(A T)\|_\infty\le C Z (bZ+\lambda L).       \tag{11}
\]
Indeed \(\|\nabla A\|_\infty\le C Z,\ \|A\|_\infty\le C bZ\), and \(A T\) uses A at the face base. This uses a coefficient common to all directions.

Use the continuous map
\[
          T_{\rm new}=T_0-A T,\qquad
          (k,w,h)_{\rm new}=\mathcal M^{-1}
                        \big(E-\mathcal N+d_1^*(A T)\big).
\]
The tensor bound follows from \(bZ=o(1)\). By (10)–(11) the other bound costs \(Z/3+o(Z)\), so Brouwer gives a fixed point. Adding the two equations there gives exactly the required logarithm, by (9). Put \(a_i=\log(e^{h_i}A_i^0)\). The displacement is \(O(Z)=o(1/b)\), and (4) implies the required angular bounds. Undo the transformation G, then pin the representative at zero by common conjugation. This preserves the estimates, proving (2).

### 5. Sharp frequency tests

Let \(P_{<s}\) be the rectangular projection \(\max_i |1-e^{\mathrm i p_i}|<s\), \(1/b\ll s\ll1\). Then
\[
               \|P_{<s}v\|_\infty\le C L^4(\lambda L s+ Z),
                          \qquad \|v\|_\infty\le C(\lambda L+Z).
                                                                    \tag{12}
\]
Before applying the sharp projection, insert the smooth cutoff of R379 (8) at s. Its first difference has first norm at most \(Cs\), so the cutoff applied to \(d_1^*T\) costs at most \(C s\|T\|_\infty\). The four one-dimensional sharp projections together cost at most \(C L^4\). This proves (12).

For example let \(D=\lfloor t^{.999}\rfloor,\ b=\lfloor t^{1.00025}\rfloor,\ X=\lambda/D^2\). Then
\[
        n^2\eta=O(t^{-.4975}),\qquad Z=O_L(t^{-1.49775}).
\]
With \(r=\lambda^{1.001}\), \(R=\lambda^{.01}\), (12) gives
\[
    b\|P_{<r}v\|_\infty=o(1),\qquad
    \|(P_{<R}-P_{<r})v\|_\infty=o(\lambda R L^{12}),\qquad
    \|(I-P_{<R})v\|_\infty=o(R).
\]
In particular \(\lambda r b=O(t^{-.00025})\). The power margin, though small, is strict. Using exact conjugation and the potential in (11) avoids a term of order \(\lambda^2\) which would exceed \(1/b\) here.

## Checks and limits

**GAP.** Only (1) and its deterministic consequences were used. Proving these local bounds for the same Wilson field, establishing a signed fluctuation estimate at the wider chart, and charging the full pressure and multiplicities are separate requirements. This calculation supplies no physical smallness on its own.
