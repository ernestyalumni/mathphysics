# YM-SEED71qvzvl. Early signed prediction on the actual long Wilson ring

## Result

Consider the ordinary fundamental SU(2) Wilson law with unit quaternions, face price \(1-\operatorname{Re}U_f\), probability Haar and coupling t. Use spatial periods \(B_i=2m\), volume \(N=(2m)^3\), and time period \(H=2\lfloor m/2\rfloor\), with \(\log m\asymp t\). Use the site-gauge-projected transfer T without an additional translation sector. Set \(U=T/\|T\|\), \(z_j=\log\operatorname{Tr}U^j\), \(A=\lfloor t^{.035}\rfloor\), \(D=\lfloor t^{.142}\rfloor\) and \(L=\log t\). Write \(X_j\) for the full spatial slice at time j on this H-ring, with periodic indexing. Use the quantities of SEED71qvzvg (VG),
\[
 \begin{split}
 J_a&=I_H(X_0;X_a),\qquad R_a=I_H(X_0;X_{-a}\mid X_a),\\
 C_a&=E_H\log U^a(X_0,X_a)-E_H\log U^H(X_0,X_0).
 \end{split}
\]
Assume the short trace bound \(z_{2A}\le C N/A^3\) at the same spatial periods and t. For integers \(2\le a\le A\) we obtain
\[
 \boxed{\begin{aligned}
 J_a/N,\quad C_a/N&=\frac{\pi^2}{240a^3}+O(\epsilon_a),\\
 R_a/N&=\frac78\,\frac{\pi^2}{240a^3}+O(\epsilon_a),\\
 \epsilon_a&=a^{-5}+A^{-3}+\frac{AL}{D}
                      +t^{-1/2}D^2 A^3 L^{3/2}.
 \end{aligned}}                                                       \tag{1}
\]
The first line means each quantity separately. Thus for \(a\to\infty,\ a/A\to0\) the actual signed coefficient \(\eta_a=(J_a-R_a)/J_a\) tends to \(1/8\). Under the additional asymptotic \(z_{2a}/N\sim(\pi^2/15)(2a)^{-3}\) the ratios \(J_a/z_{2a}, C_a/z_{2a}, R_a/z_{2a}\) tend to \(1/2,1/2,7/16\), respectively. The proof of (1) uses only the upper bound at \(2A\).

Section 7 retains the lattice dispersion and gives a uniform \(O(A^{-3})\) error per site even at fixed a. On the schedule of SEED71qvzxol (OL) it reduces the starting coefficient from \(8\pi^2/15\) to \(4\pi^2/15\). The signed prediction at the remaining distances still requires an estimate.

## Labels

**Conjectured** paper deduction pending review. **Source-claims** are the transfer and prediction identities of SEED71qvzvf (VF) and VG, single-face softening of SEED71qvzxd (XD) and the indicated short trace bounds from OL. The argument uses the conditional prism idea of SEED10–11 on all free variables in each prism. The entropy comparison centers the Gaussian at the actual conditional mean. The proof never requires a common small-error event over the exponentially many prisms.

## Evidence

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
git ls-tree -r --name-only f19b5105d "$N" | grep -E 'YM-SEED(10|11|71qvz(vf|vg|xd|xol))-'
~~~

For the two trace inputs use OL (1) with exponent \(.037<1/26\) and auxiliary width \(A_{\rm OL}=4\lceil t^{.037}/4\rceil\), distinct from A. The spatial periods \(2m\) exceed \(A_{\rm OL}\) eventually. Denote the OL thermal integral by
\[
 \Omega(j)=6\int_{[-\pi,\pi]^3}
             -\log(1-e^{-j\omega(p)})\,\frac{d^3p}{(2\pi)^3},
 \qquad
 \omega(p)=2\operatorname{arsinh}\!\left(\sqrt{\sum_i\sin^2(p_i/2)}\right).
\]
At the same coupling and spatial periods,
\[
 z_j/N=\Omega(j)+O(L/A_{\rm OL}^3)=\Omega(j)+o(A^{-3})
 \qquad(j\ge3).
\]
Since \(\Omega(j)=\pi^2/(15j^3)+O(j^{-5})\) by OL §5, this supplies both inputs. Without this source one may keep the measured or bounded \(z_{2A}\) in the error at the end of §6.

### 1. Remove only distant conditioning

Write \(\mathfrak h\) for differential entropy against probability Haar, averaged over all conditioning variables. Define
\[
         M(p,q)=\mathfrak h(X_0\mid X_{-p},X_q),\qquad 2\le p,q\le A.
\]
All laws in this definition are on H. VG (2), (5) give
\[
 0\le C_A\le J_A\le2z_{2A},\qquad
 0\le z_H\le z_{2A},\qquad 0\le C_{H-a}\le C_A,
\]
since \(5A\le H\) eventually and \(C_j\) decreases. The information in both outer slices at distance A is \(J_A+R_A\le2J_A\). Division of the three-cut density by the outer pair density gives the exact formula
\[
 M(p,q)=\mathfrak h(X_0)-z_H-C_p-C_q+C_{p+q}.
\]
Indeed the conditional density of \(X_0\) is the product of the two kernels on the p and q arcs divided by the kernel of length \(p+q\). The cost of adding \(X_{-A}\) given \(X_a\) is therefore \(C_A-C_{H-a}-C_{A+a}\in[0,C_A]\). Consequently
\[
 \begin{split}
 J_a&=M(A,A)-M(A,a)+O(J_A),\\
 R_a&=M(A,a)-M(a,a)+O(J_A),\\
 C_a&=J_a-z_H-C_{H-a}.
 \end{split}                                                         \tag{2}
\]
Thus we only need two differences of entropies in finite slabs. We will average their pins under the original long-ring law. There is no assumption of agreement between the long-ring pins and those of a shorter ring. Indeed, write \(D_0=D(P^H_{X_0,X_a}\Vert P^{2a}_{X_0,X_a})\) for the divergence to the actual shorter-ring pair. VF §1 gives exactly
\[
      D_0=z_{2a}-J_a+2C_{H-a}.
\]
Under the two short-trace inputs in the result, \(D_0/z_{2a}\to1/2\) in the same limit. Omitting the change-of-law payment loses a leading term.

### 2. Finite slabs and a wall error

Partition each spatial circle into integer intervals of lengths between D and \(2D\) by taking \(\lfloor 2m/D\rfloor\) intervals and distributing the remainder. Use the same grid in all slabs. Intervals share their endpoints. For a spatial box with side lengths \(D_i\), use vertices
\[
          [0,D_1]\times[0,D_2]\times[0,D_3]\times[0,h]
\]
in its lift, with \(2\le h\le2A\). The free links are those incident to at least one strictly interior vertex. All other box links are boundary links. Equivalently the latter lie within one of the eight boundary facets. All faces incident to a free link lie within the box. No face touches free links of two distinct boxes. In fact a tangential edge that lies in a spatial grid wall is fixed, and an edge normal to the wall is assigned to the interval containing its open segment.

Let \(\mathcal H(h)\) be the sum over boxes of the averaged conditional entropy of **all** their free links given their boundary links. Each boundary marginal is taken on the H-ring. At fixed boundary the free variables have the Wilson density with the internal faces, including or excluding the faces constant on the boundary. This follows from factorization over plaquettes. The two end slices are pinned in full. In the interior of the slab, revealing additionally the tangential spatial-wall links, including the temporal links on those walls, makes the boxes conditionally independent.

For clarity, the Haar entropy of a raw link given any other raw link readings lies between \(-C\log(2+t)\) and 0. At full pins it has density proportional to \(e^{l\cdot w}\) with \(|l|\le6t\), hence supremum at most \(C(1+t)^{3/2}\) by integrating on a ball of radius \((1+t)^{-1/2}\) about the maximum. Mixtures inherit this bound. Thus the sum of conditional entropies of any list of w such links costs at most \(Cw\log(2+t)\) in absolute value.

Apply this to the extra wall readings in the slab of length \(h=p+q\). They number at most \(C N h/D\). The part of \(X_0\) on the walls costs at most this entropy allowance. Adding the rest of the walls to the conditioning on the other part of \(X_0\) costs at most the same order, by subtracting the two conditional entropies of those wall readings. With all walls given, split each box at the now observed interior slice. The remaining free variables factor into the two shorter boxes. In particular the temporal links adjacent to the split in a strictly interior spatial column remain free, since both lengths are at least two. Chain rule, the tower property for all shared boundary pins and time translation give
\[
          M(p,q)=\mathcal H(p+q)-\mathcal H(p)-\mathcal H(q)
                          +O(NA L/D).                              \tag{3}
\]
The choice of frame in computing each of these unconditional averages of conditional entropies can be made separately.

### 3. The conditional coordinates and their near-identity event

Fix one such box. Write \(V=D_1D_2D_3\), \(W=hV\) in this section, \(p_{\partial}\) for its pins, \(\delta=t^{-1/2}\). Take the lower corner as root. On the bottom spatial layer use ordered coordinate paths to each vertex. On the top use the vertical path at that corner followed by the same spatial paths. At all intermediate vertices use the bottom paths followed by vertical lines. These paths determine a rooted tree on the box. All paths to boundary vertices are in the boundary, so their values are fixed by \(p_{\partial}\).

For every strictly interior spatial column, set to identity by these frames the vertical links from height 0 through the link ending at height \(h-1\). This is exactly one free forest edge per strictly interior space-time vertex. Each remaining edge W' from x to y is replaced by \(P_x W'P_y^{-1}\), where \(P_x\) is the path product from the root. Given the forest links these are fixed Haar isometries on the remaining free edges. In the transformed action the forest edges are identities and the transformed pins depend only on the original pins. Thus in coordinates consisting of the original free forest links and the transformed remaining edges the former are independent product Haar, independent of the latter. Their conditional entropy is zero. There is no quotient by an additional global rotation. In particular **one last temporal link per strictly interior spatial site remains free**.

Let \(\mathcal V\) be the strictly interior spatial vertices, \(\mathcal E\) the spatial edges not lying in a boundary facet of the spatial box. The remaining free quaternions are the edges in \(\mathcal E\) at levels \(1,\ldots,h-1\) and the last temporal links on \(\mathcal V\). Write
\[
               d=(h-1)|\mathcal E|+|\mathcal V|,\qquad n=3d.
\]
Use principal logs scaled by \(\delta^{-1}\) for these edges, collectively \(y\in\mathbb R^n\) on the product \(\mathcal D\) of balls of radius \(\pi/\delta\). Boundary logs are likewise scaled, and forest logs are zero. Branch singularities have zero measure for free links. On arbitrary boundary values one can assign a fixed log of length \(\pi\) at the antipode before scaling. Write \(B y+b\) for the list of ordinary oriented curls on all internal faces, including the contribution b of these pins. Here B denotes this real matrix on the free nonforest logs with the three colors included. Write
\[
 Q(y)=\tfrac12\|B y+b\|^2,\qquad \mathsf K=B^*B .
\]

The matrix \(\mathsf K\) is positive definite. For zero variations on the boundary the spatial edges at each intermediate height are sums of at most h vertical curls from the bottom. The differences of the final temporal variables along spatial edges are the sums of the h vertical curls, up to orientation, since both end planes are fixed. Final temporal variations on the lateral boundary vanish. Integrating the differences along a spatial path of length at most \(2D\) to a side recovers each final variable. These formulas also show that each diagonal entry of \(\mathsf K^{-1}\) is at most \(C hD\). Indeed each such recovering row has squared norm at most \(C hD\) using a simple straight spatial path and distinct faces, and \(B\mathsf K^{-1}B^*\) is an orthogonal projection.

By XD §1, \(E_H\exp(t|1-U_f|^2/4)\le2^{3/2}\) for each fixed face. A union bound in **one** box, of at most \(C hD^3\) faces, bounds all face chords by \(C\delta\sqrt L\) except with probability at most \(t^{-100}\), increasing the fixed constant. This is unconditional on the H-ring. At this event all scaled edge logs in the chosen frames have size at most
\[
                         R=C hD\sqrt L .
\]
Indeed a spatial edge in the bottom or top frame closes by at most \(6D\) coordinate exchanges. At intermediate heights include also at most h vertical exchanges. A final temporal edge closes by moving the whole height past the spatial path, at most \(6Dh\) exchanges. Each exchange costs one face chord by bi-invariance and the same statements hold on the sides. Passing to geodesic length costs at most \(\pi/2\). In particular \(\delta R=o(1)\) and \(\delta R^2=o(1)\). The linear curl per face differs from the scaled imaginary part of its product by \(O(\delta R^2)\), so \(\|By+b\|_\infty\le C\sqrt L\).

Call pins good if the conditional failure probability for the face event is at most \(t^{-40}\). The probability of other pins is at most \(t^{-60}\) by Markov. For good pins the transformed boundary values obey the same log bound and the conditional mean \(\bar y\) satisfies
\[
            \|\bar y\|_\infty\le C R,\qquad
            \|B\bar y+b\|_\infty\le C\sqrt L .
\]
Use the pointwise bound \(C/\delta\) on the complementary edge and curl logs. These are the only assertions about the size of the conditional center that will be needed.

### 4. Normalizations and a conditional comparison

Use \(S(y)=\sum_f(1-\operatorname{Re}U_f)\) for all internal faces in the transformed coordinates. Put
\[
 \begin{gathered}
  \ell_t=\tfrac32\log t+\log(2\pi^2),\qquad
  J(y)=\prod_e \left(\frac{\sin(\delta|y_e|)}{\delta |y_e|}\right)^2,\\
  \mathcal V_t(y)=tS(y)-\log J(y),\quad
  Z_M=\int_{\mathcal D}e^{-\mathcal V_t(y)}dy,\qquad
  M(dy)=\mathbf1_{\mathcal D} e^{-\mathcal V_t(y)}dy/Z_M .
 \end{gathered}
\]
The Haar volume in the log coordinates is \(e^{-d\ell_t}J(y)dy\), so the original conditional partition integral after the forest is integrated is \(e^{-d\ell_t}Z_M\). The Gaussian comparison G has precision \(\mathsf K\) and **actual conditional mean** \(\bar y=E_M y\),
\[
 \widehat Q(y)=\tfrac12\|B(y-\bar y)\|^2,\qquad
 Z_G=(2\pi)^{n/2}(\det\mathsf K)^{-1/2},\qquad
 G(dy)=e^{-\widehat Q(y)}dy/Z_G .
\]
For good pins we claim
\[
 \begin{split}
 D(M\Vert G)&\le C W e_h,\qquad
 \left|E_M\|B(y-\bar y)\|^2-n\right|\le C W e_h,\\
 e_h&=\delta h^2D^2 L^{3/2}+t^{-10}.
 \end{split}                                                        \tag{4}
\]

Here are the local Taylor estimates. At the face event, and also whenever the bounds on all edge logs and linear curls from §3 hold with enlarged constants, one has
\[
             |tS-Q|\le C W(\delta R^2\sqrt L+\delta^2 R^4)
                      \le C W e_h .
\]
To check this, use the four-dimensional chord \(\delta^{-1}(U_f-1)\) with squared norm twice the scaled price. Its derivative at the zero logs is the ordinary curl embedded in the imaginary space. The Taylor error is \(O(\delta R^2)\) by smoothness on the fixed small ball for each actual edge angle. The differential of the scaled chord on the free logs differs from the curl by \(O(\delta R)\) per incidence. Consequently, whenever \(\|w\|_\infty\le C R\) and \(\|Bw\|_\infty\le C\sqrt L\),
\[
           |d(tS-Q)[w]|\le C W e_h .                               \tag{5}
\]
This follows by differentiating the squared norm and retaining the bound on \(Bw\), including for \(w=y-\bar y\). On the same region \(|\log J|+|d\log J[w]|\le C W\delta^2 R^2\).

For good pins use \(G'\) equal to G restricted to \(\|y\|_\infty\le C'R,\ \|By+b\|_\infty\le C'\sqrt L\), then normalized. The mass before normalization is at least \(1-t^{-40}\) for a sufficiently large absolute \(C'\). Use the diagonal variance and projection bounds of §3, Gaussian tails and the polynomial count of coordinates. This region is inside \(\mathcal D\) and \(D(G'\Vert G)\le 2t^{-40}\). The variational bound on \(Z_M\) obtained with \(G'\) gives, with no dropped normalization,
\[
 \begin{split}
 D(M\Vert G)
   &= E_M(\widehat Q-\mathcal V_t)+\log Z_G-\log Z_M\\
   &\le D(G'\Vert G)+(E_M-E_{G'})(\widehat Q-\mathcal V_t).
 \end{split}                                                       \tag{6}
\]
In this last difference \(\widehat Q-Q\) is affine and has the same expectation under M and G. The error replacing G by \(G'\) here is at most \(C W t^{-10}\) by Cauchy. Indeed its linear part on centered variables is \(-\langle B(y-\bar y),B\bar y+b\rangle\) with variance at most \(C W L\). On M the upper bound for \(Q-tS+\log J\) on the exceptional region is \(C Wt\), by \(J\le1\) and the principal log cap. The estimates on the other regions in (6) follow from the Taylor bounds. This proves the KL assertion in (4).

For the second assertion take a smooth product cutoff \(\chi\) equal to one for every \(\delta|y_e|\le1/4\), zero if some \(\delta|y_e|\ge1/2\), with per-edge derivative \(O(\delta)\). The conditional integration by parts is
\[
  E_M\chi\,d\mathcal V_t[y-\bar y]
      =n E_M\chi+E_M d\chi[y-\bar y] .
\]
The right side differs from n by at most \(C W t^{-40}\), since cutoff transitions are exceptional. On the support of \(\chi\), the two derivatives \(d\mathcal V_t[y-\bar y]\) and \(dQ[y-\bar y]\) have absolute value at most \(C W t\) by bounded incidence and the log cap. The same bound holds for the latter on the full chart. Thus (5) permits replacing the left side by \(E_M dQ[y-\bar y]\) at cost \(C W e_h\). The latter expectation is \(E_M\|B(y-\bar y)\|^2\). This proves (4) without a square-root loss in converting KL to a second moment.

The Haar entropy at these pins is
\[
 \begin{split}
  \mathfrak h_{\rm box}
    &=\log Z_G+E_M\widehat Q-D(M\Vert G)
                     -d\ell_t+E_M\log J\\
    &=\tfrac n2\log(2\pi\mathrm e)-\tfrac12\log\det\mathsf K
                     -d\ell_t+O(W e_h).                            \tag{7}
 \end{split}
\]
For the final Jacobian expectation on the complement, each transformed remaining link has a conditional Haar density bounded by \(C(1+t)^{3/2}\), even given the pins. One can fix the forest values first and then use the one-link bound of §2, or work in the transformed action. The squared log of the one-link Jacobian is Haar integrable with an absolute integral, by the radial density proportional to \(\sin^2\theta\) on \([0,\pi]\). Hence Cauchy on the complement costs at most \(C d(1+t)^{3/4}t^{-20}\). This also justifies finiteness of the log terms in (6).

On other pins the Haar entropy is between \(-C W L\) and zero by §2. The Gaussian expression in (7) has magnitude at most \(C W L\) as well, since \(\|\mathsf K\|\le C\) by incidence and \(\operatorname{Tr}\mathsf K^{-1}\le C n hD\). Thus (7) holds after averaging all pins with the same order of error. If desired the averaged KL in (4) also obeys this order, since \(E_M\widehat Q\le C Wt\), \(\log J\le0\) and the first line of (7) gives an upper bound \(C Wt\) on that KL even at bad pins.

### 5. The slab determinant with both plane pins and all side pins

Work first in one color. Let \(\partial\) be the spatial gradient from \(\mathcal V\) extended by zero at the boundary, and \(\mathrm d_1\) the spatial curl on the relative edge space \(\mathbb R^{\mathcal E}\), extending the omitted tangential edges by zero. For variations write \(w_i\) for the spatial edges at time i, \(w_0=0\), and q for the last temporal variables. Up to a common choice of orientation for q the quadratic form of \(\mathsf K\) is
\[
  \sum_{i=1}^{h-1}\|\mathrm d_1 w_i\|^2
   +\sum_{i=0}^{h-2}\|w_{i+1}-w_i\|^2
   +\|w_{h-1}-\partial q\|^2 .                                     \tag{8}
\]
The three colors enter independently in this form. The boundary shifts in Q have already been accounted for in (6).

Use normalized Dirichlet sines \(\sin(\pi k_j x_j/D_j)\), \(1\le k_j<D_j\), on the interior vertices in axis j. For edge component i replace the sine in i by the normalized half-step cosine \(\cos(\pi k_i(x_i+1/2)/D_i)\), with \(0\le k_i<D_i\). This is a complete orthogonal system by the ordinary finite interval transforms. Each forward difference takes a sine to the corresponding cosine with multiplier \(v_i=2\sin(\pi k_i/(2D_i))\). On a spatial face use the cosine system in both edge directions. Thus the gradient and curl at a fully positive index are the column v and exterior product with v. There is one longitudinal direction with squared gradient eigenvalue \(\lambda_k=|v|^2\), and two transverse directions with squared curl eigenvalue \(\lambda_k\). At an index with exactly one zero, only the edge component pointing in that zero direction is present. It is transverse and its squared curl eigenvalue is again \(\lambda_k\). There are no other indices, in particular no constant spatial mode.

For each longitudinal index (8) consists of the temporal increments from zero, ending at \(\sqrt{\lambda_k}\,q_k\). The change to the h increments is triangular of absolute determinant \(\sqrt{\lambda_k}\), so the determinant contribution is \(\lambda_k\), independent of h. In each transverse direction (8) has the \(h-1\) dimensional tridiagonal precision with diagonal \(2+\lambda_k\) and off-diagonal \(-1\). Its determinant by the two-term recurrence is
\[
 \frac{\sinh(h\omega_k)}{\sinh\omega_k}
  = e^{(h-1)\omega_k}\frac{1-e^{-2h\omega_k}}{1-e^{-2\omega_k}},
 \qquad 2(\cosh\omega_k-1)=\lambda_k .
\]
All eigenvalues \(\lambda_k\) used here are positive, including the one-zero indices. Combining (7) and (8) for the whole grid, there are constants \(c_0,c_1\) independent of h at fixed grid and t such that
\[
 \begin{split}
  \mathcal H(h)&=c_0+c_1 h+F(h)+O(N h e_h),\\
  F(h)&=\tfrac32\sum_{\rm boxes}\sum_{k\ {\rm transverse}}
                         -\log(1-e^{-2h\omega_k}) .                 \tag{9}
 \end{split}
\]
The sum counts the two transverse copies for each all-positive index. The factor three in the numerator counts color. The full Haar normalization in (7), including the number of last temporal variables, is affine in h. Pinning or removing the last variables in (8) would incorrectly give a time-dependent longitudinal determinant.

### 6. Frequency sum and actual signed coefficient

For \(2\le h\le 2A\), we have uniformly
\[
        F(h)/N=\frac{\pi^2}{240 h^3}+O(h^{-5}+D^{-1}h^{-2}).        \tag{10}
\]
For the proof set \(k_j\pi/D_j=p_j\) and
\(\omega(p)=2\operatorname{arsinh}((\sum_j\sin^2(p_j/2))^{1/2})\)
on \([0,\pi]^3\). The summand is nonnegative and decreases in every coordinate. For the all-positive indices the rectangular sum times the mesh volume lies between the integral and the integral with the first mesh strip in each coordinate removed, by comparing opposite corners of cells. Each removed strip costs at most \(C D^{-1}h^{-2}\), since \(\omega\ge c|p|\) and the integral on a two-dimensional coordinate plane is \(O(h^{-2})\). The one-zero sum after multiplication by the three-dimensional mesh volume is bounded by the same order using that plane comparison. This handles the logarithmic singularity without evaluating the summand at the origin.

The leading result per spatial site is therefore \(3/\pi^3\) times the three-dimensional octant integral on \([0,\pi]^3\). Replacing \(\omega(p)\) by \(|p|\) costs \(O(h^{-5})\) by \(|\omega-|p||\le C|p|^3\) and the derivative bound \(2h/(e^{2ch|p|}-1)\). Extending the radial integral to infinity costs an exponentially small error. The value is
\[
       \frac{3}{2\pi^2}\int_0^\infty r^2[-\log(1-e^{-2hr})]dr
           =\frac{3}{2\pi^2}\frac{2\zeta(4)}{(2h)^3}
           =\frac{\pi^2}{240h^3}.
\]
Summing with the actual box volumes uses \(\sum V=N\).

Substitute (9) into (3) and (2). The two differences annihilate all terms affine in h. With
\[
 E_*=C\left(z_{2A}+N\left[AL/D+t^{-1/2}D^2A^3L^{3/2}
                                     +A t^{-10}\right]\right),
\]
this gives
\[
 \begin{split}
 J_a&=F(a)-F(A)-F(A+a)+F(2A)+O(E_*),\\
 R_a&=F(a)-F(2a)+F(A+a)-F(A)+O(E_*).
 \end{split}
\]
These formulas retain the finite closing price explicitly. Now (10) proves (1). In relative units at \(a\le A\) the wall term is bounded by \(C t^{-.002} L\) and the action comparison by \(C t^{-.006}L^{3/2}\). They vanish even though the number of boxes grows exponentially. The requirement \(a/A\to0\) removes the separate closing price at leading order.

To identify the signed coefficient, use the reveal order and independent observation of VF §2. At a fresh spatial link W of \(X_0\), with earlier links P, set \(A_s=(P,sW+\sqrt{s}\,G)\) for a standard four-dimensional Gaussian G. Take \(Y=X_a,\ Y'=X_{-a}\). With the same observation on both sides, put
\[
 b(Y)=E[W\mid A_s,Y]-E[W\mid A_s],\qquad
 c=E[W\mid A_s,Y,Y']-E[W\mid A_s].
\]
The inner product sums over links and integrates over \(s>0\) and the actual law at each s. Let \(\mathcal K\) predict a function of \(Y'\) from Y given \(A_s\), identifying the reflected spaces, and set \(d=(I+\mathcal K)^{-1}b\). By VF §§2–3 and VG (3), \(\|b\|^2=2J_a\). Define
\[
 \gamma_a=\frac{\langle b,2\mathcal K(I+\mathcal K)^{-1} b\rangle}{\|b\|^2},
 \qquad
 \mathcal R_a=\tfrac12\|c-d(Y)-d(Y')\|^2 .
\]
For \(J_a>0\) the exact identity is
\[
 \eta_a=\frac{J_a-R_a}{J_a}
        =\gamma_a-\frac{\mathcal R_a}{J_a}.
\]
Use zero for both coefficients if \(J_a=0\). The result is
\[
      \eta_a=\tfrac18+O(a^3\epsilon_a)
                  \qquad(a\to\infty,\quad a/A\to0).                 \tag{11}
\]
This is a statement about the **signed** coefficient with its residual. It does not imply an upper bound of \(1/8+o(1)\) on \(\gamma_a\) alone. Since \(J_a-R_a=z_H+2C_{H-a}+C_{2a}\), this coefficient belongs to \([0,1]\). In the unshifted first line of VG (2) the choice \(q=\eta_a\) gives a valid contraction with this coefficient.

For \(a_i=2^i a_0\), \(a_0\to\infty,\ a_l/A\to0\), (11) gives
\[
 \sum_{i<l}\big|\log(8\eta_{a_i})\big|
 \le C\left[a_0^{-2}+(a_l/A)^3+t^{-.002}L+t^{-.006}L^{3/2}\right]=o(1).
\]
Indeed the inverse-square errors sum forward and the cubic errors sum backward. There is no extra logarithm from counting the levels. The leading early response produces the geometric factor \(8^{-l}\). It supplies no fixed strict improvement over that factor in this limit.

### 7. Exact lattice correction and the remaining physical test

Keep the lattice dispersion in §6. Evenness in the three coordinates gives
\[
              F(h)/N=\tfrac12\Omega(2h)+O(D^{-1}h^{-2}).
\]
In particular the error here is \(o(A^{-3})\) uniformly in the entire slab range. The wall and conditional comparison costs per site in \(E_*\) are also \(o(A^{-3})\). Every term with argument at least A in the two differences in §6 costs \(O(A^{-3})\) per site. Using the two trace inputs from OL, uniformly for \(2\le a\le A\) we get
\[
 \boxed{\begin{aligned}
   J_a/N,\quad C_a/N,\quad D_0/N
       &=\tfrac12\Omega(2a)+O(A^{-3}),\\
   R_a/N&=\tfrac12[\Omega(2a)-\Omega(4a)]+O(A^{-3}),\\
   (J_a-R_a)/N&=\tfrac12\Omega(4a)+O(A^{-3}).
 \end{aligned}}                                                    \tag{12}
\]
Here \(D_0\) is the divergence of §1 at the indicated a. The first line follows separately for each quantity, using \(C_{H-a}\le C_A\) in the divergence identity. In particular \(\Omega(2a)\asymp a^{-3}\) for all \(a\ge2\), by positivity at bounded a and the large-a expansion. On any dyadic list \(a_i=2^i a_0\) with \(a_0\ge2,\ a_j=o(A)\), this yields
\[
 \begin{split}
   \eta_{a_i}
      &=\frac{\Omega(4a_i)}{\Omega(2a_i)}
                       \big[1+O((a_i/A)^3)\big],\\
   \prod_{i<j}\eta_{a_i}
      &=\frac{\Omega(2a_j)}{\Omega(2a_0)}
                       \big[1+O((a_j/A)^3)\big].
 \end{split}                                                       \tag{13}
\]
The ratios telescope, and the sum of the relative errors is geometric. This also covers fixed \(a_0\), where replacing the initial lattice integral by its continuum leading term need not have vanishing relative error.

**A local consequence independent of the trace inputs.** There is a four-slice check on the same ring. Let \(4\le h\le 2A-2\), take \(h=p+q\) with p and q as close as possible, and let \(\Delta\) denote a forward unit difference. The exact formula in §1 gives
\[
 \begin{split}
 \Delta_p\Delta_q M(p,q)
    &=C_h-2C_{h+1}+C_{h+2}\\
    &=I_H(X_1;X_{h+1}\mid X_0,X_{h+2}).
 \end{split}
\]
For the second equality the likelihood ratio conditional on the two outside slices is
\[
 \frac{U^h(X_1,X_{h+1})U^{h+2}(X_0,X_{h+2})}
      {U^{h+1}(X_0,X_{h+1})U^{h+1}(X_1,X_{h+2})}.
\]
Use the actual wall count of §2, with \(h+2\) in place of \(2A\), and the same grid. Equations (3), (9) and the lattice sum then give
\[
 \frac{\Delta_p\Delta_q M(p,q)}{N}
   =\Delta_h^2[\tfrac12\Omega(2h)]
     +O\!\left(h L/D+t^{-1/2}D^2h^3L^{3/2}+h t^{-10}+D^{-1}h^{-2}\right).
\]
No bound on \(z_{2A}\) is needed because the mixed difference removes the distant contribution exactly. For \(h\to\infty,\ h\le t^{.023}\) the error is \(o(h^{-5})\), since \(6(.023)<.142\) and \(2(.142)+8(.023)<1/2\). The lattice difference is \((\pi^2/20+o(1))h^{-5}\). To see this, integrate the second derivative of \(x\mapsto\Omega(2x)/2\) at \(x=h+u+v\) over the unit square. In its frequency integral change variables to \(y=xp\). After multiplying by \(x^5\), the integrand apart from constant factors is
\[
 (2x\omega(y/x))^2\frac{e^{-2x\omega(y/x)}}{(1-e^{-2x\omega(y/x)})^2}.
\]
It is bounded by \(C(1+|y|^2)e^{-c|y|}\) on the rescaled cube and converges almost everywhere to the expression with \(x\omega(y/x)\) replaced by \(|y|\). The limiting integral equals the second derivative of \(\pi^2/(240x^3)\) evaluated at \(x=1\). Thus
\[
 \frac{h^5}{N}\,I_H(X_1;X_{h+1}\mid X_0,X_{h+2})
   \longrightarrow \frac{\pi^2}{20}
   \qquad(h\to\infty,\ h\le t^{.023}).
\]

**Aligned physical schedule.** Use OL §6 with any \(0<\kappa<.035\),
\[
    l=\left\lfloor\log_2\frac{H}{2t^\kappa}\right\rfloor,\qquad
    b=\left\lfloor\frac{H}{2^{l+1}}\right\rfloor,\qquad a_i=2^i b.
\]
Then \(b\asymp t^\kappa,\ 2a_l\le H,\ 2a_l/H\to1\). Write \(V_j=z_H+C_j\) to avoid confusion with the transfer U. VG (2) at \(q=\eta_a\) reads
\[
 V_{2a}=\eta_a V_a-(2-\eta_a)C_{H-a}\le\eta_a V_a.
\]
The identity also holds when \(J_a=0\), since all terms then vanish. The kernel identities and the conditional projection give \(0\le\eta_a\le\gamma_a\le1\). Hence for any choice \(\eta_{a_i}\le q_i\le1\),
\[
 \begin{split}
  z_m&\le z_H\le V_{a_l}\le J_b\prod_{i<l} q_i\\
     &\le \left(\frac{4\pi^2}{15}+o(1)\right)\prod_{i<l}(8q_i).
 \end{split}                                                       \tag{14}
\]
Indeed (12) gives \(J_b=(\pi^2/240+o(1))N/b^3\), and \(N/(2^l b)^3\to64\). This improvement over the prefactor in OL (10) uses the actual mutual information at b. Taking \(q_i=\gamma_{a_i}\) is valid on every step, but (13) applies to the coefficient with the residual retained.

For example take \(j\le l\) with \(a_j=o(A)\), and use the exact \(\eta_{a_i}\) for \(i<j\). The rescaled product over those steps tends to one by (13) and \(b\to\infty\). A sufficient remaining condition is
\[
 \boxed{\displaystyle
    \liminf_{t\to\infty}\sum_{j\le i<l}\log\frac{1}{8q_i}
       \ \ge\ \log\frac{4\pi^2}{15\cdot.030}.}                       \tag{15}
\]
A zero factor denotes infinite gain. The later \(q_i\) may again be either the signed coefficient or any proved upper bound, including the spectral response. The signed sum allows individual increases. Under (15), (14) yields \(\limsup z_m\le.030\) and therefore \(\limsup K_m\le.060\) for \(K_m=2z_m-z_{2m}\). In particular \(K_m<.061\) eventually on such a family, with no divisibility condition on m.

**GAP.** The estimate (15) on the remaining physical separations is open. The early-range calculation controls \(\eta_a\) and gives no matching upper estimate for \(\gamma_a\) after dropping the residual. All laws used here have the ordinary site projection with no additional translation sector. No continuum mass gap follows from these short-distance estimates.
