# YM-R158s | A covariant Dirichlet trial with a power-law error rate

## Result

Use the neutral, periodic, fundamental \(SU(2)\) Wilson law on the
\(b\times(2b)^3\) strip, with \(b\ge512\) divisible by four. Put
\(W=b(2b)^3\) and \(S=\sum_p(1-\tau_p)\), counting each face once
and taking \(\tau_p\) to be the real fundamental trace divided by
two. Expectations use the density proportional to \(e^{-tS}\)
against product probability Haar. Let
\(\mathcal X=(X_0,X_{b/2})\) be the spatial links on two time slices.
For all \(t\ge1\),
\[
 \boxed{\qquad
 \frac{t^2}{W}\mathbb E_t\operatorname{Var}_t(S\mid\mathcal X)
      \ge\frac92-C\left(\frac1b+t^{-1/3}\right).
 \qquad}                                                              \tag{1}
\]
Here and below \(C\) denotes an absolute finite constant, allowed to
increase from one bound to the next. Constants depend only on dimension and the normalized \(SU(2)\) action. They are independent
of \(t,b\) and the integer truncation \(k\) used below. In particular
no relation between \(t\) and the side lengths is required.

For \(g=24b^4\sqrt{C_b^{\rm opt}}\) of YM-R155 (8), the cut inequality
of YM-R158s gives
\[
     4g^2\le\operatorname{Var}_t S-
      \frac W{t^2}\left[\frac92-C\left(\frac1b+t^{-1/3}\right)\right].
                                                                         \tag{2}
\]
This improves the rate of the polynomial Hessian trial. It uses a
truncated inverse of a positive covariant **scalar** Laplacian.
The Wilson Hessian itself may have negative eigenvalues.

## Labels

**conjectured**. Paper argument pending independent review. The calculation
proves a lower bound on variance lost by conditioning. It assumes no
large-volume heat asymptotic. An upper bound for the remaining response
of the strength required by YM-R155b is open.

## 1. Conditional score and a general trial

Use the round unit three-sphere on each link. Set
\(\Lambda_*=\{x:x_0\ne0,b/2\}\) and vary all four positive links
based at each site in \(\Lambda_*\). Call this set of links \(I\).
The complement of \(I\) fixes the two cuts and some additional
temporal links. All gradients and covariant derivatives in the
score calculation are taken in the product of the spheres in \(I\).
Write
\[
       D=\nabla S,\qquad H=\nabla^2 S,\qquad
       R_Y=t\langle D,Y\rangle-\operatorname{div}Y
\]
for a smooth vector field \(Y\) in these variables. We identify
a Hessian with its symmetric tangent endomorphism. Write
\(\mathbb E=\mathbb E_t\) and
\(V_{\rm hid}=\mathbb E_t\operatorname{Var}_t(S\mid\mathcal X)\).

Integration by parts at fixed complement gives
\(\mathbb E[R_Y\mid\mathcal X]=0\) by iterated conditioning and
\(\mathbb E[F R_Y]=\mathbb E\langle\nabla F,Y\rangle\). Test
\(S-\mathbb E[S\mid\mathcal X]\) against \(R_Y/(2t)\) by expanding
the nonnegative mean squared error. Then
\[
 \begin{split}
 t^2 V_{\rm hid}
    &\ge\mathbb E\operatorname{div}Y-\tfrac14\mathbb E R_Y^2,\\
 \mathbb E R_Y^2
    &=\mathbb E\left[
       \operatorname{Tr}((\nabla Y)^2)+2|Y|^2+tH(Y,Y)\right].
 \end{split}                                                          \tag{3}
\]
For the second line differentiate \(R_Y\) in
\(\mathbb E\langle\nabla R_Y,Y\rangle\). In a normal frame
the term \(tD_jY^i\nabla_iY^j\) integrates to
\(\nabla_j(Y^i\nabla_iY^j)\), with repeated indices summed.
Subtracting \(Y^i\nabla_i\nabla_jY^j\) leaves the trace of
the square and \(\operatorname{Ric}(Y,Y)=2|Y|^2\).
This is the score identity of the polynomial trial.

We shall use two elementary size estimates
\[
 \mathbb E|D|^2\le72W/t,\qquad
 \mathbb E S\le C W\,\log(2t)/t.                                      \tag{4}
\]
For the first, \(t\mathbb E|D|^2=\mathbb E\Delta S\). A face
involves at most four differentiated links, each contributing
\(3\tau_p\) to the Laplacian of its cost. For the second, the
Haar mass of the identity ball of radius \(t^{-1/2}\) on one
sphere is at least \(c t^{-3/2}\) for an absolute \(c>0\), by
the radial density \((2/\pi)\sin^2 r\). Restrict all \(4W\)
links to these balls. Each face has cost at most \(8/t\)
by the triangle inequality, so the partition is at least
\(e^{-48W}(ct^{-3/2})^{4W}\). Convexity of its logarithm from
zero gives the second bound since \(Z(0)=1\) and \(-(\log Z)'(t)\le-\log Z(t)/t\).

## 2. The covariant operators

Write a tangent variation as \(U_i(x;s)=\exp(s v_i(x))U_i(x)\),
with \(v_i(x)\) an imaginary quaternion in the orthonormal unit
frame. This is the frame of right-invariant vectors. On site fields
with three real components define the orthogonal shifts, differences
and scalar Laplacian
\[
  T_i f(x)=\operatorname{Ad}_{U_i(x)}f(x+e_i),\qquad
  d_i=T_i-1,\qquad L=\sum_i d_i^*d_i .
\]
Use unit counting weights on sites and links. Let the gradient
\(Gf\) have components \(d_i f\). Define the curl by
\[
              (Bv)_{ij}=d_i v_j-d_jv_i,\qquad i<j .
\]
These operators act on the full periodic arrays before restriction.
Compress the scalar \(L\) to the site set \(\Lambda_*\) by zero
extension followed by restriction, calling the result \(L_*\).
On the four link components denote its four equal copies by
\(\mathcal L\). Let \(K,J\) be the analogous compressions of
\(B^*B,GG^*\) to \(I\). Both are positive semidefinite.

We need two deterministic error estimates. With
\[
            E_1=H-K,\qquad E_2=K+J-\mathcal L
\]
one has
\[
             \|E_1\|_{\rm HS}^2+\|E_2\|_{\rm HS}^2\le C S.              \tag{5}
\]
Each error has at most a fixed number of nonzero three by three
blocks per row and per column.

To check \(E_1\), write the plaquette trace as the quaternion
inner product of the two paths
\(A=U_i(x)U_j(x+e_i)\), \(A'=U_j(x)U_i(x+e_j)\).
Its cost is \(|A-A'|^2/2\). When \(A=A'\), the Hessian quadratic
form of this cost is exactly
\[
 |v_i(x)+\operatorname{Ad}_{U_i(x)}v_j(x+e_i)
       -v_j(x)-\operatorname{Ad}_{U_j(x)}v_i(x+e_j)|^2.
\]
This is the squared curl component. Make the two paths equal
for this calculation by replacing only \(U_i(x+e_j)\) by
\(U_j(x)^{-1}A\). The change in chord norm is
\(\sqrt{2(1-\tau_p)}\). The curl component uses just the two
links based at \(x\) for its adjoint matrices, so it is unchanged.
Hessian components in the invariant frames are Lipschitz on
the fixed compact four-link product, since geodesic distance is
bounded by \(\pi/2\) times chord distance. Thus the per-face
Hessian difference in squared norm is at most \(C(1-\tau_p)\).
Each link belongs to six faces. Summing using this bounded overlap
gives \(\|\sum_p X_p\|_{\rm HS}^2\le6\sum_p\|X_p\|_{\rm HS}^2\) for these face errors \(X_p\), since each block is present in at most six of them. Compressing proves the first estimate.

For \(E_2\), the diagonal direction blocks vanish because \(d_i\)
is normal. In row \(i\), column \(j\ne i\), the full block is
\([d_i,d_j^*]=[T_i,T_j^*]\). Its squared norm is that of
\([T_i,T_j]\) by orthogonality of \(T_j\). This last commutator
compares exactly the two preceding paths in the adjoint
representation followed by a common shift. For a unit quaternion
\(q\) with real part \(z\),
\(\|\operatorname{Ad}_q-1\|_{\rm HS}^2=8(1-z^2)\le16(1-z)\).
Summing over sites and ordered directions and compressing proves
(5). Sparsity follows from the same local formulas. No assumed
bound on a gauge chart, choice of a global frame of holonomies,
or smallness event is used.

## 3. The Dirichlet trial and the flat return estimate

For an integer \(k\ge1\) let
\[
    M=1-L_*/16,\qquad
    P_*=\tfrac1{16}\sum_{j=0}^{k-1}M^j,\qquad
    P=\operatorname{diag}(P_*,P_*,P_*,P_*),\qquad Y=PD.
\]
All fields are smooth. Since \(\|d_i\|\le2\), \(0\le L_*\le16\)
and \(0\le M\le1\). Thus \(P\) is symmetric positive,
\(\|P\|\le k/16\), \(P_*L_*=1-M^k\).
Denote by \(\nu_j(0)\) the scalar return probability at step \(j\)
on the full periodic lattice for the lazy walk with probability
\(1/2\) to stay and \(1/16\) for each of the eight neighbors.
A block of \(M\) on sites is a scalar weight of this walk times
an orthogonal color matrix, with moves outside \(\Lambda_*\)
killed. The diagonal block of \(M^j\) therefore has norm at most
\(\nu_j(0)\) by the path expansion. This holds for all fields
even when the walk winds around the torus.

For all \(j\ge0\),
\[
             \nu_j(0)\le C\big[(1+j)^{-2}+b^{-4}\big].               \tag{6}
\]
Indeed, the Fourier multiplier of the scalar step is
\(1-\tfrac14\sum_i\sin^2(\pi n_i/L_i)\) on sides
\(L_i=b,2b,2b,2b\). With centered integer representatives its
\(j\)-th power for \(j\ge1\) is at most
\(\exp(-j\sum_i n_i^2/L_i^2)\). Sum the product bound and use
\(L_i^{-1}\sum_n e^{-j n^2/L_i^2}\le L_i^{-1}+\sqrt{\pi/j}\).
The time-zero case is immediate. In particular
\[
 \begin{split}
   0\le \operatorname{Tr} M^k&\le C W(k^{-2}+b^{-4}),\\
   \sup_x\|(P_*^2)_{xx}\|&\le C\,h_k,\qquad
                   h_k=\log(2k)+k^2/b^4 .
 \end{split}                                                          \tag{7}
\]
For the last inequality the coefficient of \(M^j\) in \(P_*^2\)
is at most \((j+1)/256\) and \(j\le2k-2\).

Since \(K_{ii}\) before compression is
\(\sum_{j\ne i}d_j^*d_j\), summing the four compressed diagonal
blocks gives \(3L_*\). The use of the same site set in all directions
is essential here. We obtain
\[
  \operatorname{Tr}(PK)=3\operatorname{Tr}(1-M^k)
     \ \in\ [9W-C W(b^{-1}+k^{-2}),\,9W] .                            \tag{8}
\]
There are three colors at each of \(W(1-2/b)\) retained sites.

## 4. Controlling the trace of the square

For a symmetric link operator \(A\) write
\(\widehat A=P^{1/2}AP^{1/2}\). Then
\[
 \|\widehat E_i\|_{\rm HS}^2
    \le\|P E_i\|_{\rm HS}^2\le C h_k S,\qquad i=1,2.                  \tag{9}
\]
The first comparison follows in an eigenbasis of \(P\) from
\(p_a p_c\le(p_a^2+p_c^2)/2\) and symmetry. For the second,
each column of \(E_i\) has bounded block support by (5).
On any single link block a vector \(v\) satisfies
\(\|Pv\|^2\le C h_k\|v\|^2\) by (7). Sum over the bounded
support using Cauchy–Schwarz and then over columns.

We have \(\widehat K,\widehat J\ge0\) and
\(\widehat K+\widehat J=\widehat{\mathcal L}+\widehat E_2\)
with \(0\le\widehat{\mathcal L}\le1\). Taking a trace against
\(\widehat K\) gives, with \(X=\|\widehat K\|_{\rm HS}\),
\[
 X^2\le\operatorname{Tr}\widehat K+X\|\widehat E_2\|_{\rm HS},
 \qquad X\le3\sqrt W+C\sqrt{h_k S}.
\]
Expand \(\widehat H=\widehat K+\widehat E_1\), use (9) and
\(|\operatorname{Tr}\widehat E_1|\le\sqrt{12W}\|\widehat E_1\|_{\rm HS}\).
By cyclicity the result is
\[
 \operatorname{Tr}\big[2PH-(PH)^2\big]
    \ge\operatorname{Tr}(PK)
              -C\left(\sqrt{W h_k S}+h_k S\right).                    \tag{10}
\]
Nothing here requires \(H\) positive. The square roots of \(P\)
are used only in this pointwise trace argument.

## 5. Derivative losses of the trial

We give the estimates in detail because a derivative bound for
the operator norm by itself need not control a sum over links.
The required bounds are
\[
 \begin{split}
 \mathbb E\operatorname{div}(PD)
         &=\mathbb E\operatorname{Tr}(PH)+O(W k^3/t),\\
 \mathbb E R_{PD}^2
         &=2\mathbb E\operatorname{Tr}((PH)^2)+O(W k^4/t).
 \end{split}                                                          \tag{11}
\]

For a tensor field \(A\) of tangent endomorphisms define \(a_j(A)\)
for \(j=0,1,2\) as the supremum over fields and block rows \(\ell\)
of
\[
     \sum_{r}\sum_{\alpha_1,\ldots,\alpha_j}
       \big\|(\nabla^j A)_{\ell r;\alpha_1\ldots\alpha_j}\big\|_{\rm op}.
\]
The row and column indices \(\ell,r\) are links with three-dimensional
tangent blocks. Each derivative index runs over all individual unit
frame vectors of the product. Use iterated covariant derivatives,
including the connections on derivative slots. At \(j=0\) the
inner sum is absent. In these norms the order-zero row sum of
the four-copy extension of \(M\) is at most one, using block norms
of orthogonal matrices. The order-one and order-two row sums are
bounded by \(C\). Indeed each row involves at most nine blocks,
each depending on at most a fixed number of nearby links.
In the first derivative of a block we include the link carrying the adjoint matrix and the connections at its row and column links. The stay-put term \(\tfrac12 I\) is parallel.
The invariant frames on the sphere have bounded connection
coefficients and the product connection has no interaction
between distinct link factors. The same local observation bounds
\(a_j(H)\le C\) for \(0\le j\le2\), by smoothness of each
four-link face function through order four.

The covariant product rule gives
\(a_j(AB)\le\sum_{r=0}^j\binom jr a_r(A)a_{j-r}(B)\).
For a power of the four-copy step, at most \(j\) factors receive
derivatives. The row bound one on all the other factors therefore
gives \(C(1+n)^j\) at power \(n\) through order two. Summing the
powers and applying the rule yields
\[
     a_j(P)\le C k^{j+1},\quad
     a_j(PH)\le C k^{j+1},\quad
     a_j(PHP)\le C k^{j+2},\qquad 0\le j\le2 .                         \tag{12}
\]

Put \(L_A(v)=(\nabla_v A)D\). Then
\(\nabla(AD)=AH+L_A\).
In an orthonormal frame the trace of \(L_A\) is
\((\nabla_i A)^i{}_rD^r\), now using scalar component indices.
Integrate this term once more by parts, using
\(t\mathbb E\langle D,Z\rangle=\mathbb E\operatorname{div}Z\)
for the contraction \(Z_r=(\nabla_i A)^i{}_r\).
At a point the resulting divergence contracts two derivative
indices of \(A\). There are at most \(4W\) link rows and a
fixed number of color indices per block, giving
\[
        |\mathbb E\operatorname{Tr}L_A|\le C W a_2(A)/t .              \tag{13}
\]
This proves the first line of (11). Applying (13) with \(A=PHP\)
also gives
\[
       t\mathbb E H(PD,PD)
        =\mathbb E\operatorname{div}(PHPD)
        =\mathbb E\operatorname{Tr}((PH)^2)+O(W k^4/t).
\]
All traces and derivatives here are of intrinsic tensors. The scalar
component formulas can be evaluated in a normal frame agreeing with
the chosen product basis at the point.

For the trace of \((\nabla(PD))^2\) in (3) the cross term has
one copy of
\[
      \operatorname{Tr}(PH L_P)
          =(PH)^i{}_j(\nabla_i P)^j{}_r D^r.
\]
Integrate by parts against \(D^r\) as in (13). The derivative
on the first factor costs at most
\(C W a_1(PH)a_1(P)/t\), and on the second at most
\(C W a_0(PH)a_2(P)/t\). Indeed, for each fixed output link
of the first factor, sum its column and derivative indices using
its row bound, and use the uniform row bound at that column for
the next factor. Requiring a derivative index to equal a contracted
component only restricts this sum of absolute values. Both costs
are \(O(W k^4/t)\).

For the quadratic error, symmetry of \(\nabla_\alpha P\) in
the endomorphism slots gives both row and column sums bounded
by \(a_1(P)\) after summing over \(\alpha\). In particular
\[
  \|L_P\|_{\rm HS}^2=\sum_\alpha |(\nabla_\alpha P)D|^2
                      \le a_1(P)^2 |D|^2 .
\]
For each \(\alpha,\ell\), bound the squared norm of the sum over
columns by the block row sum times the sum of block norms weighted
by \(|D_r|^2\). Sum over \(\alpha,\ell\) using the column bound.
Thus \(\mathbb E|\operatorname{Tr}(L_P^2)|\le C W k^4/t\) by (4).
Finally \(\mathbb E|PD|^2\le C W k^2/t\). Substituting in (3)
proves the second line of (11).

A weaker check avoids derivatives of order two on \(P\).
For symmetric \(A=P,PHP\), the preceding row and column argument
gives \(\|L_A\|_{\rm HS}\le a_1(A)|D|\). Direct Cauchy–Schwarz in
the two divergence errors and the cross term then costs at most
\(C W k^3/\sqrt t\), using
\(\|PH\|_{\rm HS}\le C k\sqrt W\). The quadratic error stays
\(O(W k^4/t)\). Thus the weaker tradeoff replaces \(k^4/t\) in (14) by \(k^3/\sqrt t+k^4/t\). This gives the weaker exponent \(1/5\)
by taking \(k\) of order \(t^{1/10}\).

## 6. The rate and its limits

Combining (3), (8), (10) and (11) with (4) yields the explicit
tradeoff
\[
 \frac{t^2}{W}V_{\rm hid}\ge\frac92-
 C\left[
   \frac1b+\frac1{k^2}+\frac{k^4}{t}
        +\sqrt{\frac{h_k\log(2t)}{t}}
        +\frac{h_k\log(2t)}{t}
 \right].                                                             \tag{14}
\]
Take \(k=\lceil t^{1/6}\rceil\). Then
\(h_k\le C[\log(2t)+t^{1/3}/b^4]\), so the square root is at most
\[
 C\left[\frac{\log(2t)}{\sqrt t}+
               \frac{\sqrt{\log(2t)}}{b^2 t^{1/3}}\right]
       \le C(t^{-1/3}+b^{-1}).
\]
Its square obeys the same final bound for \(t\ge1\). This proves
(1), including when the walk length is large relative to the
side lengths.

The integration by parts holds the temporal links with base times
at the cuts fixed. The resulting expectations then integrate over
those links as well. Their omission from the trial field was
charged in (8). The response interpretation in (2)
uses the separate spatial cut identity in YM-R158s, with exactly
the original spatial cuts in that identity. The polynomial trial
based on \(H\) and this one based on \(L_*\) provide alternative
bounds on the same variance. Adding their subtractions would
double count that variance. There is no pointwise heat upper
bound, physical seed or gap claim in this argument.

## Not done / not checked

GAP: no uniform physical bound on the remaining response. The reference to the cut inequality in YM-R158s is to notes/YM-R158s-cut-variance.md §1. The other calculations in this packet are alternatives, each applied to the same underlying variance. This packet originated in a parallel Codex calculation. It has no new lattice measurements or formal replays.
