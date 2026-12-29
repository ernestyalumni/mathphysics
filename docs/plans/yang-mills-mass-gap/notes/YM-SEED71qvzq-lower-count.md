# YM-SEED71qvzq. A lower count of actual Wilson states from noisy slice observables

## Result

Use the fundamental SU(2) Wilson transfer T on the periodic spatial cube of side \(2m\), at one coupling \(\beta\to\infty,\ m\ge\beta\). Put \(N=(2m)^3,\ U=T/\|T\|\). Use **one-step** energies \(-\log u_i\) of its positive eigenvalues. All counts include multiplicities and exclude the Perron state. They hold even in the sector invariant under translation by m in a prescribed spatial axis.

There are absolute constants \(r_0,c_0,c_1,c_2,C>0\) such that for integer
\(r_0\le r\le c_0\sqrt\beta\), \(M=\lfloor c_1 N/r^3\rfloor\),
\[
 \boxed{\quad
 \#\{i>1:-\log u_i\le Cd/r\}
            \ \ge\ {M\choose d},\qquad 1\le d\le c_2 M .
 \quad}                                                            \tag{1}
\]
In the same sector, including the vacuum in the trace, for integer \(h\ge1\),
\[
            \log\operatorname{Tr} U^h\ge c M\exp(-Ch/r).           \tag{2}
\]
In particular the trace at \(h\le c\sqrt\beta\) has logarithm at least \(c'N/h^3\). The power of h is the spatial dimension.

There is a cost to approximating **the whole short operator** in SEED71qvzl. At \(b=\lceil512\beta^{1/3}\rceil\), even an operator-norm tolerance of \(\beta^{-100N}\) for \(U^b\) requires log rank at least \(cN\beta^{-1/4}(\log\beta)^{3/4}\). This leaves room between lower and upper exponents. The proof does not require that much rank to estimate a thermal trace ratio at time m.

## Labels

**Conjectured** pending independent review. **Source-claims** for the transfer convention and the ordinary unit-width strip bound. The auxiliary frame and Gaussian prediction arguments were developed with a parallel paper calculation. The PI and author-side readers checked the rectangular, variation, prediction and counting estimates. The PI suggested recording the fixed-tolerance corollary in §8. No numerical data enter.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in SEED60-rotation SEED71qg-fixed-moments SEED71qvzf-spectral-cubature SEED71qvzl-short-cylinder SEED71qvzn-diagonal-sectors
do
    git show 2d0d088b0:"$N/YM-$f.md" | grep -n '^#'
done
~~~

### 1. The stationary step and an estimation inequality

Write \(a(x)=e^{-\beta M_{\rm sp}(x)/2}\) for the magnetic half weight, \(dx\) for probability product Haar on spatial links, and
\[
      D(x,y)=a(x)e^{-\beta|x-y|^2/2}a(y),\qquad T=D\Pi=\Pi D ,
\]
where \(\Pi\) averages site gauges. These are raw coordinates, before fixing any forest. The Gaussian acts on the ambient \(p=12N\) real coordinates. The strictly positive kernel D is positive semidefinite. Its simple normalized Perron vector \(\psi>0\) is gauge and translation invariant, so the norm of D as an operator is the same \(\lambda\) as for T. Use
\[
         \pi(dx)=\psi(x)^2dx,\qquad Pf=D(\psi f)/(\lambda\psi).
\]
The Markov operator P is self-adjoint with spectrum in \([0,1]\). On gauge invariants it is unitarily equivalent to U on that subspace. The spatial law \(\pi\) is the limit of the ordinary periodic Wilson slice laws as the even time period goes to infinity with all spatial sizes and \(\beta\) held fixed. Indeed the trace with a bounded multiplier divided by \(\operatorname{Tr}T^n\) converges by the simple top eigenvalue and trace class. We use this limit for local moments and integration by parts, which will be uniform over sufficiently long even time periods.

Let X have law \(\pi\), let G be an independent standard Gaussian in the ambient space and put \(\delta=\beta^{-1/2}\). For real bounded functions f and q on the slice and ambient space respectively,
\[
 \langle f,(1-P)f\rangle_\pi\le E|f(X)-q(X+\delta G)|^2.            \tag{3}
\]
The same holds under square integrability. Put \(J(z,x)=c_\beta e^{-\beta|z-x|^2}\), with \(c_\beta\) chosen for unit Lebesgue second norm in z. With \(B=a\psi\), set
\[
 H_q(z)=\int J(z,y)B(y)q(2z-y)\,dy .
\]
Expand \(\|J(Bf)-H_q\|_{L^2(dz)}^2/\lambda\). The first term is \(\langle f,Pf\rangle_\pi\). The overlap of the two J's integrates to \(e^{-\beta|x-y|^2/2}\), and the normalized z in that overlap is \((x+y+\delta G)/2\). Thus the cross inner product divided by \(\lambda\) is \(E f(X)q(X+\delta G)\). The last squared term is
\(E q(X+\delta G)q(Y+\delta G)\le E q(X+\delta G)^2\) with the stationary step \((X,Y)\) independent of G. This proves (3). We apply it to gauge-invariant f. Inserting the projected step for general raw functions would be invalid.

For an ambient polynomial V, put \(\widehat V=e^{-\delta^2\Delta/2}V\), a finite polynomial. Conditional on X, \(\widehat V(X+\delta G)\) has mean \(V(X)\). The terms by Gaussian degree are orthogonal, with squared norms
\[
                \frac{\delta^{2j}}{j!}\|\partial^j V(X)\|^2,
                        \qquad j\ge0 .                            \tag{4}
\]
The tensor norm sums ordered coordinate slots. Degree one is \(\delta\,\partial V(X)[G]\). These identities follow by comparing coefficients in \(e^{u\cdot X} e^{\delta u\cdot G-\delta^2|u|^2/2}\) and its two-source Gaussian product. We use componentwise real derivatives, including for quaternion matrices.

### 2. A rectangle estimate uniform in the long time limit

We need a summable bound for moving the endpoints of average paths. Here is a derivation on the required periods. Work on the ordinary four-torus with even time length at least \(2m\). Take
\(R=\lfloor\beta^{1/10}\rfloor\) and \(l\) the largest dyadic number at most \(\beta^{1/40}\). For axis-aligned rectangles of maximum side t at most a fixed multiple of \(\sqrt\beta\), the second norm of the holonomy chord obeys
\[
                   D_2\le C\delta(\sqrt t+t/\sqrt l).             \tag{5}
\]
We first prove \(C\delta\sqrt t\) for \(t\le l\). The argument is a shorter-scale version of SEED71qg, with no use of its particular aspect ratio.

Write \(d\) for forward cubical coboundary and h for the signed indicator of the filling faces in a lifted chart with a corner at the origin. On the infinite four-dimensional lattice put \(v=(-\Delta_{\rm lat})^{-1}d^*h\) on edges. The positive scalar Laplacian, acting componentwise, equals \(dd^*+d^*d\) in the positive-base indexing, so \(d^*dv=d^*h\). Its Green function and differences through order two are bounded by \(C(1+|x|)^{-2-j}\) at order j. Indeed on smooth dyadic frequency shells of scale u the multiplier \(1/\sum_i|e^{ik_i}-1|^2\) with j difference factors has order \(u^{j-2}\), losing one power per derivative. Integrating by parts six times in the largest direction gives \(C u^{2+j}(1+u|x|)^{-6}\), summable with the stated bound. The smooth region off zero is handled by the same integration by parts.

We have \(\|dv\|_2^2=\langle d^*h,(-\Delta_{\rm lat})^{-1}d^*h\rangle\le Ct\) in counting norm by summing the inverse squares along each of the four runs. This equality also follows from the Fourier identity. As a sum of at most \(Ct^2\) first differences of the Green function, v has second norm at most \(Ct^2\), first norm at most \(Ct^2R\) in the box of radius \(2R\), and order-j differences at most \(Ct^2 R^{-3-j}\) on the radius-R annulus for \(j=0,1\). Cut v off smoothly to b, keeping radius \(R/2\) unchanged and vanishing outside R. The product rule, including the \(O(R^{-2})\) second differences of the cutoff, gives
\[
       \|db\|_2\le C(\sqrt t+t^2/R^2),\qquad
       \|d^*db-d^*h\|_1\le Ct^2/R.                                \tag{6}
\]
The latter commutator has entries \(O(t^2/R^5)\) on \(O(R^4)\) edges.

Use the fixed signed coordinate tree from the origin with frames \(g_x\), and framed edges \(L_e=g_x U_e g_y^*\), \(e=xy\), on this chart. In this note \(U_e\) denotes a raw link. An edge closed by the tree is a product of at most a fixed number of conjugated unit-width strips of lengths \(O(1+|x|)\), by commuting the edge past later runs. By SEED60 (1), for any fixed order p,
\[
                  \|1-L_e\|_{L^p}\le C_p\delta\sqrt{1+|x|}.
\]
In a unit imaginary direction i take the simultaneous left field with coefficients \(\delta b_e\,g_x^*\mathrm i g_x\). This field is divergence free in product Haar. On a tree edge traversed backwards the occurrence at the end of the tail path makes this a right generator. In the other cases the coefficient does not read the varied edge. Along its flow every tree frame changes on the left by an exponential in i, since the transported increments commute. Thus the flowed links are exactly \(g_x^*\exp(t'\delta b_e\mathrm i)g_x U_e\) at parameter \(t'\), in initial frames.

Write Z for the derivative of the scaled action \(\mathcal S=\beta\sum_f(1-\operatorname{Re}U_f)\). Integration by parts gives \(E Z^2=E\mathcal S''\). The second derivative per face at identity framed links is \(|db|^2\) there. Every other product in the difference contains at least one \(L_e-1\) or conjugate and at most two insertion factors, with \(\beta\delta^2=1\). Even the linear error bound gives
\[
                  E Z^2\le \|db\|_2^2+C\delta\sqrt R\,\|b\|_2^2
                         \le Ct .
\]
With \(A_e=\delta^{-1}\operatorname{Im}L_e\), the first derivative has linear part \(\langle db,\mathrm i\cdot dA\rangle\). The remaining terms have second norm at most \(C\delta R\|b\|_1\). Indeed the constant term and terms with one real increment vanish, and two increments cost \(C\delta^2R\) by fourth moments. Hence \(\|\langle d^*h,A\rangle\|_{L^2}\le C(\sqrt t+\delta R^2t^2+t^2/\sqrt R)\le C\sqrt t\) by (6) and the three colors. Multiplying the boundary links in order adds at most \(C\delta t^3\) in second norm after scaling. To see this, the chord error beyond the sum of the increments costs at most the sum of their pairwise chord products by telescoping, and each increment's real part has magnitude half its squared chord. The fourth moments on the boundary use distance \(O(t)\). This proves the small-rectangle assertion.

To double one side, condition on tangential links on the midpoint and opposite reflection planes. The two half-paths with common endpoints are conditionally independent and identically distributed. Their squared quaternion difference has conditional mean at most twice the mean squared difference from the pinned midpoint transport. Thus doubling costs at most \(\sqrt2\) in second norm. The sides in use fit strictly inside the half periods. Split each side into its distinct binary pieces of lengths at least l and a single shorter remainder. On each tile double the large lengths from l, leaving a shorter side unchanged. A tile costs at most \(C\delta\sqrt l\) times the product of \(\sqrt{u/l}\) over its large sides u. The holonomy of the whole rectangle is a product of conjugated tile holonomies by recursive cuts. Summing geometrically proves (5).

### 3. Paths with two movable ends

We use the following construction in dimensions \(d_0=3,4\) inside a chart of diameter \(O(r)\). Each endpoint ranges over a box of side at most \(C_*r\) with a fixed \(C_*\). For each endpoint x build an outgoing path by visiting in turn independent uniform lattice vertices in
\[
            x+[t,3t/2]^{d_0},\qquad t=1,2,4,\ldots,T ,
\]
where T is dyadic between \((4C_*+4)r\) and twice that length. Finish at a uniform common terminal w in the box \([3T,4T]^{d_0}\) relative to the lower corner of the endpoint box. Use the same w for both ends, independently of all intermediate waypoints. Join consecutive vertices by steps in fixed coordinate order. Connect z to x by the outgoing path from z followed by the reverse of that from x. Denote the quaternion mean of the transports by \(H_{zx}\). All averages are deterministic, independent of the Wilson field. The paths have length at most \(Cr\), and each link is used at most twice by monotonicity of each half.

For a raw link j and integers \(n\ge1\), let \(p_{zx}(j_1,\ldots,j_n)\) be the probability a path visits every listed link, allowing repeated indices. Write \(\langle j-x\rangle=1+\operatorname{dist}(j,x)\) in the chart. Then
\[
 \begin{split}
 p_{zx}(j)&\le C(\langle j-z\rangle^{1-d_0}
                           +\langle j-x\rangle^{1-d_0}),\\
 \sum_{j_2,\ldots,j_n} p_{zx}(j_1,\ldots,j_n)&\le (Cr)^{n-1}p_{zx}(j_1).
 \end{split}                                                      \tag{7}
\]
At scale t all transverse coordinates of a given leg come from two independent endpoints with independent coordinates, each with atom masses at most \(C/t\), including the first step at \(t=1\). Each possible leg is within distance \(Ct\) of its starting endpoint z or x at that scale. Sum over the eligible dyadic t. The second bound counts the remaining slots on a fixed path. In particular \(\sum_j p_{zx}(j)^2\le C\).

Let \(g_x\) be the canonical coordinate transport from a fixed corner o in the endpoint box. We also allow a fixed interior root, using signed runs. For adjacent x,y with \(e=xy\) and \(r\le\sqrt\beta\), ordinary Wilson second norms obey
\[
 \|H_{zx}-g_z^*g_x\|_2\le C\delta(\sqrt r+r/\sqrt l),\qquad
 \|H_{zx}U_e-H_{zy}\|_2\le C\delta.                               \tag{8}
\]
Here and below a probability subscript on a random matrix or vector uses its indicated Euclidean norm. For the first bound, compress each outgoing path successively to canonical order by joining the compressed run list to the next leg. At scale t this costs a bounded number of swaps of coordinate runs of size at most \(Ct\). Each swap costs a rectangular chord, and consecutive parallel runs concatenate or cancel. A final comparison through o takes a bounded number of swaps at scale T. Sum (5) geometrically. For the second bound couple the z paths and w identically, and couple x and y waypoints at each scale by maximal overlap. The probability of a mismatch at t is at most \(C/t\). Above the last mismatch the two outgoing paths coincide from their next common waypoint. Compress the two lower pieces up to that waypoint, including e, as just described. Conditional on deterministic paths with last mismatch at t the chord costs at most \(C\delta(\sqrt t+t/\sqrt l)\). Include a unit scale term even if there is no mismatch. Minkowski over paths now costs at most
\(C\delta(1+\log(2r)/\sqrt l)\le C'\delta\).
The paths may be used in a finite long-time torus first. All rectangles in (5) fit, and the three-dimensional estimates pass to \(\pi\).

### 4. An invariant observable on a spatial cube

Fix a real smooth bump supported strictly inside the unit three-cube with a nonzero derivative in the first coordinate. On the r-box use its values at \(x/r\), multiplied by \(1/r\), as a two-cochain \(\omega\) in orientation 12, zero in the other orientations. Put \(\alpha=d^*\omega\), extending by zero. By finite differences and Riemann sums, for r sufficiently large
\[
 \begin{gathered}
 d^*\alpha=0,\quad |\alpha_e|\le Cr^{-2},\quad
 |\nabla_{\rm lat}\alpha_e|\le Cr^{-3},\\
 \|\alpha\|_1\le Cr,\qquad c/r\le\|\alpha\|_2^2\le C/r .           \tag{9}
 \end{gathered}
\]
Use endpoints z and x in this spatial box, including its boundary. Use normalized counting measure for root and endpoint matrices, ordinary sums over cochain edges. Quaternion matrices act on the right quaternionic Hilbert space of columns by left entries. Their kernel composition uses a normalized sum over the intermediate index. Write \(\|\cdot\|_{\rm HS}\) for the square root of the mean squared entry norm. Put
\[
 \begin{split}
 K&=HH^*,\\
 A_{zz'}&=\frac1{2\delta}\sum_{e=xy}\alpha_e
     (H_{zx}U_e H_{z'y}^* - H_{zy}U_e^* H_{z'x}^*) .
 \end{split}                                                      \tag{10}
\]
Stars on individual quaternions mean conjugation. Thus \(A^*=-A,\ K\ge0,\ \operatorname{Tr}K\le1\). In traces of Hermitian matrices count quaternionic multiplicities. With \(H^0_{zx}=g_z^*g_x\) from (8), \(K^0=H^0(H^0)^*\) is the projection onto the unit column \(q^0_z=g_z^*\). Whenever K has a separated top quaternionic line, let q be a normalized top column. Then
\[
      W=\langle q,Aq\rangle=\delta^{-1}\sum_{e=xy}
          \alpha_e\operatorname{Im}(Q_x U_e Q_y^*),\qquad
      Q_x=\operatorname{avg}_z q_z^*H_{zx}.                        \tag{11}
\]
Here W has three real components. Under a site gauge H transforms on both endpoints, A and K by conjugating the root indices. Changing the column by a common right unit changes W by conjugation, so \(|W|\) is unambiguous.

Choose a smooth \([0,1]\)-valued function \(\chi\) vanishing on \((-\infty,.8]\), equal to one on \([.9,\infty)\). Define
\[
                    f=\chi(\|K\|_{\rm HS}^2)\cos(\Omega |W|),      \tag{12}
\]
set to zero where the cutoff vanishes. Its support has a fixed top gap because \(\lambda_1(K)\ge\|K\|_{\rm HS}^2\) and \(\operatorname{Tr}K\le1\). The frequency \(\Omega\) will be a sufficiently large absolute constant.

We will prove, for an arbitrarily small fixed \(\eta>0\), after choosing \(\Omega\) large and then \(c_0\) small,
\[
 \begin{split}
 E_\pi\big|E_\pi[f\mid{\cal F}]\big|&\le\eta,\quad
 E_\pi f^2\ge .4,\\
             \langle f,(1-P) f\rangle_\pi &\le C/r .              \tag{13}
 \end{split}
\]
In the first line \({\cal F}\) is generated by the spatial links on this slice outside a fixed \(Cr\)-enlargement of the cube, or is any subfield of that exterior field. The conditional bound is in true mean. We do not need estimates uniform in arbitrary prescribed external links.

### 5. Oscillation on the true spatial law

Work first on the ordinary finite four-torus. Set the observation slice at time 0. Extend the edge coefficients into four dimensions by
\[
           b_e(t)=\alpha_e\,\zeta(t/r)/\|\alpha\|_2^2 ,
\]
with a smooth compactly supported real \(\zeta\) equal to one at zero, using zero coefficients in the time direction. Then
\(\|b\|_\infty\le C/r,\ \|b\|_2^2\le Cr^2,\ \|db\|_2^2\le C\).
Take the four-dimensional version of §3 from the same fixed corner o at time zero, using a box also containing this time support and its incident neighbors. Write \(B_x=H^{(4)}_{ox}\). Use the same canonical paths on the observation slice for (8) in both dimensions. For each of the three unit colors i use the smooth vector field
\[
         {\cal D}_{\mathrm i} U_e=\delta b_e (B_x^*\mathrm i B_x)U_e ,
                        \qquad e=xy .
\]
There is no need to assume these fields are Haar divergence free. If \(\mu\) is the Wilson law with scaled action \(\mathcal S\),
\[
                         \|\operatorname{div}_\mu{\cal D}_{\mathrm i}
                             \|_{L^2(\mu)}\le C .                  \tag{14}
\]

Here are details. For a smooth vector field V on the product of unit spheres, integration by parts gives
\[
  E_\mu(\operatorname{div}_\mu V)^2
     = E_\mu\left[\operatorname{tr}((\nabla V)^2)
        +\operatorname{Ric}(V,V)+\operatorname{Hess}\mathcal S(V,V)\right].
\]
Indeed expand \(-V\cdot\nabla(\operatorname{div}V-\nabla\mathcal S\cdot V)\), commute covariant derivatives and integrate one divergence. The two terms with \(\nabla\mathcal S\) times a first derivative cancel. The trace of the square is bounded above by the squared Hilbert–Schmidt norm. By (7) the squared derivative norm of each \(B_x\), summed over all input coordinates, is at most C. Thus the first two terms are bounded above by \(C\delta^2\|b\|_2^2\), including the derivative of the final \(U_e\).

For the last term use geodesics on each sphere with initial direction V, so the insertion colors are frozen. For the four factors of a face, move each exponential to the left to express the product as
\(\prod_{j=1}^4\exp(t'\delta s_j b_j c_j)\,U_f\)
with traversal signs \(s_j\) and imaginary colors \(c_j\) of norm at most one at the base. A negative traversal transports its color along the prefix including that edge. By (8) each color differs in second norm by at most \(C\delta\) from \(B_{\rm base}^*\mathrm i B_{\rm base}\). The real part of the second derivative, before the last \(U_f\), is \(-\delta^2|\sum s_j b_j c_j|^2\). The imaginary part is a sum of commutators times \(\delta^2 b_j b_k\), each commutator bounded by \(2|c_j-c_k|\). It pairs with \(\operatorname{Im}U_f\) of second norm \(O(\delta)\). Using Cauchy, the expected Hessian is bounded above by
\(C\|db\|_2^2+C\delta^2\|b\|_2^2\).
This proves (14).

To differentiate (11), take a smooth cutoff \(\xi\) equal to one in a small fixed neighborhood of \(H^0\) and zero outside a slightly larger one, as a function of \(\|H-H^0\|_{\rm HS}^2\). Choose both neighborhoods so that on the larger one \(\chi=1\), the top gap is bounded below and the projection of \(q^0\) onto the top line has norm above \(1/2\). Normalize that projection for q there. We have
\[
      E(1-\xi)\le C\delta^2 r^2,\qquad
      |{\cal D}_{\mathrm i}\xi|+\|{\cal D}_{\mathrm i}q\|_2
           +\sup_x|{\cal D}_{\mathrm i}Q_x|\le C\delta              \tag{15}
\]
where derivatives of the section are needed only on this neighborhood. Indeed (8) gives the probability bound. Each path or canonical transport differentiates at cost \(C\delta\) by its length and \(\|b\|_\infty\). The top projection has bounded derivative there, by the spectral gap or the resolvent circle around 1. Also on this set
\(\|q-q^0\|_2\le C\|H-H^0\|_{\rm HS}\), so each \(Q_x\) differs in second probability norm with this restriction by at most \(C\delta r\) from \(g_x\). Norms of q-columns here and below use normalized counting.

A useful cancellation holds for any variations \(R_x\) of \(Q_x\). In the derivative of (11) the terms
\(\sum_e\alpha_e\operatorname{Im}(R_x Q_x^*+Q_y R_y^*)\)
sum to zero by \(d^*\alpha=0\). What remains is bounded in norm by
\[
      \delta^{-1}\sum_e|\alpha_e|(|R_x|+|R_y|)\,|Q_x U_e-Q_y|.    \tag{16}
\]
The last difference has second probability norm at most \(C\delta\) by Cauchy over z and (8), regardless of the selected unit q. Hence the frame variation costs \(C\delta r\) in first norm. The direct derivative of \(U_e\) in (11) gives i up to an \(L^1\) error \(C\delta r\) on the same set. Indeed replace \(Q_x,Q_y,B_x\) by \(g_x,g_y,g_x\), and \(g_x U_e g_y^*\) by 1, using (8), the unit-width strip bound and (15). The remaining weights are \(\alpha_e^2/\|\alpha\|_2^2\). In particular
\[
              E\xi|{\cal D}_{\mathrm i}W-\mathrm i|\le C\delta r.  \tag{17}
\]

For \(v\in{\mathbb R}^3\) set
\(F(v)=v|v|^{-3}\int_0^{|v|}s^2\cos(\Omega s)\,ds\), smoothly extended at zero. Then \(\operatorname{div}F=\cos(\Omega |v|),\ \|F\|_\infty\le C/\Omega,\ \|\nabla F\|_\infty\le C\), by integration and differentiation. For any real function u of the exterior in (13) with \(|u|\le1\), all variations fix u. Integrate \(\sum_{\mathrm i}{\cal D}_{\mathrm i}[\xi F_{\mathrm i}(W)]\) against u. Equations (14)–(17) give
\[
               |E u f|\le C(\Omega^{-1}+\delta r+\delta^2 r^2).
\]
This also holds at twice the frequency. With \(\cos^2 t=(1+\cos(2t))/2\), paying the small discarded set once more proves the first line in (13) by duality. All integrands tested against u before taking the long-period limit in this conclusion are bounded functions of the one spatial slice.

### 6. Prediction from a single noisy slice

Apply (4) to the polynomials K and A in the ambient coordinates. In every word a reverse link is the quaternion conjugate, a real linear map. No group inverse is used off the sphere. Form
\(\widetilde K=\widehat K(X+\delta G),\ \widetilde A=\widehat A(X+\delta G)\). They remain Hermitian and skew-Hermitian respectively, though \(\widetilde K\) need not be positive. Use (12) on this pair with a normalized top column, setting the prediction to zero unless the largest eigenvalue exceeds .65 and the gap exceeds .25. The predictions are measurable and bounded by one.

We give the derivative estimates underlying this choice. Denote \(L^2\) over X, with tensor or matrix norms inside, by \(\|\cdot\|_{[2]}\). In contractions with q freeze a uniformly bounded unit column depending on X. For every \(n\ge1\) the following bounds hold.
\[
 \begin{split}
 \|\partial^n K\|_{\rm HS}&\le C^n r^{(n-1)/2}\quad\text{pointwise},\\
 \|A\|_{[2]}&\le Cr,\qquad \sup_{z,z'}\|A_{zz'}\|_{[2]}\le Cr,\\
 \|\partial^n A\|_{[2]}&
 \le C^n\left[r^{(n+1)/2}+\delta^{-1}r^{(n-2)/2}
                  +{\bf1}_{n\ge2}\delta^{-1}r^{n/2}\right],\\
 \|\langle q,\partial^n A\,q\rangle\|_{[2]}&
 \le C^n\left[r^{n/2}+\delta^{-1}r^{(n-2)/2}
                  +{\bf1}_{n\ge2}\delta^{-1}r^{(n-1)/2}\right].
 \end{split}                                                      \tag{18}
\]
The norms sum all ordered real derivative coordinates. Matrix indices use normalized Hilbert–Schmidt norm.

To verify these estimates, at a fixed ordered list of derivative links a transport derivative of H is bounded by \(C^n p_{zx}(j_1,\ldots,j_n)\). A single path visits any link at most twice and the differentiated product at unit inputs is bounded. Counting the coordinate choices and assigning slots to a bounded number of factors costs only \(C^n\). Squaring and summing the remaining slots after fixing the first costs at most \((Cr)^{n-1}p_{zx}(j_1)^2\) by (7). This proves the first estimate for H and hence for K by the product rule and normalized averaging.

For one end contracted with q, every selected top column on \(\lambda_1(K)\ge .7\) satisfies \(\|q\|_\infty\le 1/.7\) by the eigen-equation and \(|K_{zz'}|\le1\). In the last estimate of (18) and the following argument take such a bounded column, or any column with a fixed absolute bound. After the root average the first-slot majorant at x is
\[
      b_{xj}=C\big(r^{-2}+\langle j-x\rangle^{-2}\big)
\]
on the \(O(r)\) enlarged chart and zero outside. In particular
\[
  \sup_x\|b_{x\cdot}\|_2\le C,\quad
  \Big\|\sum_{e=xy}|\alpha_e|(b_{x\cdot}+b_{y\cdot})\Big\|_2
                 \le C\sqrt r.                                    \tag{19}
\]
Indeed the entries of this sum are at most \(C/r\) by (9) and summing inverse squares over the three-dimensional box. The uncontracted bound for a fixed z has the extra \(C\langle j-z\rangle^{-2}\) and costs at most Cr in the second estimate of (19). These are bounds on deterministic majorants, also valid when q depends on X. For higher slots the triangle inequality in the remaining tensor norm gives these same entrywise majorants multiplied by \(C^n r^{(n-1)/2}\).

In A, if all derivatives hit just the first transport, subtract the sum with the two terms replaced by
\[
        (\partial^n H_{zx}) H_{z'x}^*-(\partial^n H_{zy})H_{z'y}^* .
\]
It is zero by (9). The remaining factors at the other end are adjacent differences bounded in second norm by \(C\delta\) by (8), which applies before contraction. This gives the first terms of the A bounds by (19) and Minkowski, and also the undifferentiated bound by the identical subtraction. Derivatives all at the second end work the same way. If a derivative hits the central link, its slot fixes the cochain edge. The remaining slots have a crude squared support cost \((Cr)^{n-1}\) per pair of paths, and the squared sum over the marked slot costs \(C\|\alpha\|_2^2\). This gives the second terms. Finally, if both transport factors are hit but the link is untouched, fix a first slot of each factor. The tensor of their two majorants costs at most
\[
        \Big\|\sum_e|\alpha_e| b_{x\cdot}\otimes b_{y\cdot}\Big\|_2
              \le C\sqrt r ,
\]
by taking the second index norm first, then (19). The uncontracted cost is Cr. The remaining slots cost \(C^n r^{(n-2)/2}\) in norm. This gives the last terms of (18).

Use \(\Delta K=\widetilde K-K,\ \Delta A=\widetilde A-A\). Summing (4) with (18) gives
\[
 \begin{split}
 \|\Delta K\|_{L^2(G\mid X)}&\le C\delta,\qquad
 \|\Delta K-\delta\,\partial K[G]\|_{L^2(G\mid X)}
                            \le C\delta^2\sqrt r,\\
 \|\Delta A\|_{L^2(X,G)}&\le C(r^{-1/2}+\delta r),\\
 \|\langle q,\Delta A\,q\rangle\|_{L^2(X,G)}
                            &\le C(r^{-1/2}+\delta\sqrt r).
 \end{split}                                                      \tag{20}
\]
Here one can bound each tail by a geometric sum in \(C\delta\sqrt r\), which tends to zero uniformly. The column in the last line is the true one wherever used. The norms in the first line are uniform in X.

It remains to account for choosing the column from the noisy matrix. Discard \(\|\Delta K\|_{\rm HS}>1/100\) at squared prediction cost \(O(\delta^2)\) by boundedness. On the retained event, if either cutoff is nonzero then \(\lambda_1(K)>.77\) and the gap of K is above .54, by its trace bound and the Hilbert–Schmidt cutoff. Thus the extra gap test passes. Compare the columns by projecting the true q onto the perturbed top line and normalizing. This is a valid choice because only the absolute value in (12) matters. In this local section write
\[
             \widetilde q=q+\mathcal L(\Delta K)
                          +O_2(\|\Delta K\|_{\rm HS}^2).           \tag{21}
\]
Here the remainder is deterministic in normalized column norm, by expanding the top projection on a fixed radius resolvent circle about \(\lambda_1(K)\), then normalizing. Quaternionic projections can equivalently be expanded in the usual complex matrix representation, keeping the full top doublet. The derivative is
\(\mathcal L(E)=(\lambda_1-K)^{-1}_{q^\perp}(1-qq^*)E q\), with the projection and products in normalized counting measure.

For each input coordinate j, \(u_j=\mathcal L(\partial_j K)\) has a **deterministic entrywise majorant** of normalized first norm \(C/r^2\). In fact
\[
              |u_j(z)|\le C(r^{-2}+\langle z-j\rangle^{-2})
\]
within the enlarged chart of input links. By (7) the right side bounds \((\partial_j K)q\) pointwise. The projection off q preserves this majorant up to constants. For \(v=(1-qq^*)\partial_j K\,q\), write
\(u_j=v/\lambda_1+(\lambda_1-K)^{-1}_{q^\perp} K v/\lambda_1\).
Since K maps normalized first norm to supremum norm with norm at most one, the second term has second norm \(O(r^{-2})\) and then supremum norm \(O(r^{-2})\) by its equation. Consequently
\[
              \sum_j E|\langle u_j,Aq\rangle|^2\le Cr              \tag{22}
\]
by the uniform second norms of the entries in (18), the bound on q and the \(O(r^3)\) input coordinates. Here and in (22) set these terms to zero off the stated gap region.

In comparing the two W's, the term with \(\Delta A\) and the true columns has the last bound of (20). The linear column term from \(\delta\,\partial K[G]\) has second norm \(C\delta\sqrt r\) by (22) and independent Gaussian coordinates. Its higher-degree linear remainder from the first line of (20) has second norm at most \(C\delta^2 r^{3/2}\) by conditioning on X and using (18). These give total squared cost \(C/r\) when \(\delta r\le1\). The remaining terms, by (21), are bounded by
\[
        C\big(\|A\|_{\rm HS}\|\Delta K\|_{\rm HS}^2
                   +\|\Delta K\|_{\rm HS}\|\Delta A\|_{\rm HS}\big).
\]
Their **first** norm is at most \(C(\delta^2 r+\delta/\sqrt r)\le C/r\) by (20) and Cauchy. First norm suffices here because the cutoff cosine is bounded and Lipschitz. For linear error u and remaining error v its squared change is at most \(C_\Omega(|u|^2+|v|)\). The change of the cutoff itself costs \(O(\delta^2)\) in mean square. Applying (3) proves the second line of (13).

### 7. From many probes to multiplicities

Take \(M=\lfloor c_1 N/r^3\rfloor\) boxes with disjoint fixed enlargements, also disjoint from all their half-translates along the chosen spatial axis. This is possible by regular packing in one half of the torus with space left at its two ends. Form \(f_i\) by averaging the two copies of (12) on each pair. These are invariant under the half-translation. Each has
\[
 E f_i^2\ge(.4-\eta)/2,\quad
 E|a_i|\le\eta,\quad
 \langle f_i,(1-P)f_i\rangle\le C/r,\qquad
 a_i=E[f_i\mid f_1,\ldots,f_{i-1}] .
\]
For the first use (13) on one member with the other as exterior test. For the second use the same bound for each member against all bounded tests of the preceding pairs. The third follows by convexity. Put \(b_i=(f_i-a_i)/2\), using a measurable function of the preceding invariant readings for \(a_i\). These variables have magnitude at most one and conditional mean zero at their respective steps. At \(h_0=\lfloor c_*r\rfloor\), with \(c_*>0\) small enough and \(r_0\) large, we have
\[
                     \langle b_i,P^{h_0}b_i\rangle\ge c'>0.       \tag{23}
\]
Indeed the spectral inequality \(1-u^{h_0}\le h_0(1-u)\) gives the lag bound on \(f_i\). Replacing \(f_i\) by \(f_i-a_i\) loses at most \(3\eta\) by stationarity and boundedness. Take \(\eta\) small at the outset.

For each subset I put \(b_I=\prod_{i\in I} b_i\). These form a Bessel family of bound one in \(L^2(\pi)\), with \(b_\varnothing=1\). To see this, conditional on X generate independent signs of means \(b_i(X)\). Their unconditional law is product fair by conditioning on the last index in every nonempty product. The Walsh basis of this sign law contracts under conditional expectation given X to the displayed family. In particular every nonempty product has zero mean. For \(0<t\le1/2\), with Y now at lag \(h_0\), Jensen and \(\log(1+z)\ge z-2z^2\) give
\[
 \sum_I t^{|I|}\langle b_I,P^{h_0} b_I\rangle
       =E\prod_i(1+t b_i(X)b_i(Y))
       \ge \exp[(c't-2t^2)M].                                      \tag{24}
\]
No independence between different physical boxes was used.

Choose an absolute large \(K_*>1\) and let \(t=K_*d/M\le c'/4\). Terms with \(|I|<d\) contribute at most \(d(eK_*)^d\) by the binomial bound. For \(|I|\ge d\) the contribution of eigenvalues with \(u_i^{h_0}<e^{-(K_*+2)d}\) is at most \((1+t)^M e^{-(K_*+2)d}\le e^{-2d}\). The rest is at most \(t^d\) times the number of eligible excited levels by the Bessel bound. If this count were below \({M\choose d}\), (24) would imply
\(e^{c' K_* d/2}\le (d+1)(eK_*)^d+e^{-2d}\), impossible for all \(d\ge1\) on fixing \(K_*\) sufficiently large. This proves (1), since \(h_0\ge c_*r/2\).

For any integer \(h\ge1\), positivity and convexity of powers in the spectral probability of \(b_i/\|b_i\|\) imply a lag correlation at least \(c'e^{-Ch/r}\) from (23). For \(h\le h_0\) use monotonicity and for \(h\ge h_0\) use Jensen with exponent \(h/h_0\), noting \(\|b_i\|\le1\). Repeat (24) with t one fourth this lower bound. The left side is at most the full sector trace at h by the Bessel bound. This proves (2), including the stated short-time specialization by taking \(r=\max(r_0,h)\).

### 8. Which compression is expensive

Take d a fixed small positive fraction of M in (1). This gives at least \(\exp(cN/r^3)\) excited levels below energy \(C N/r^4\). For the short power b in the result take
\(r=\lceil C'(\beta^{1/3}/\log\beta)^{1/4}\rceil\) with \(C'\) sufficiently large. Then the one-step energy bound is at most \(N\beta^{-1/3}\log\beta/8\), and each corresponding eigenvalue of \(U^b\) exceeds \(\beta^{-100N}\) for all sufficiently large parameters. Min–max, or a kernel vector on this subspace for any lower rank approximation, gives the asserted rank cost.

For general operator tolerance \(0<\epsilon<1\) at b, take
\[
          d=\min(\lfloor c_2M\rfloor,\lfloor r\log(1/\epsilon)/(2Cb)\rfloor).
\]
Whenever \(d\ge1\) the necessary rank is at least \(1+{M\choose d}\), since the corresponding powered ratios are at least \(\sqrt\epsilon\). At the b above, \(r=\lfloor c_0\sqrt\beta\rfloor\) and fixed \(\epsilon\in(0,1)\), the log rank is at least \(c_\epsilon\beta^{1/6}\log m\). Taking \(\epsilon=\beta^{-A}\) with fixed \(A>0\) adds a factor \(\log\beta\). Indeed \(\log {M\choose d}\ge d\log(M/d)\), and \(M/d\) grows at least as a fixed power of m in either case because \(m\ge\beta\).

Another consequence concerns tail bounds paid by a single shorter heat trace. On families with \(\log m\asymp\beta\), (2) with \(r=\lfloor c_0\sqrt\beta\rfloor\) implies
\(\log\operatorname{Tr} U^h\ge m^{3-o(1)}\) for \(h=o(\beta^{3/2})\).
Thus in
\[
      \sum_{-m\log u_i>Y}u_i^m
          \le \exp(-(1-h/m)Y)\operatorname{Tr}U^h
\]
the right side cannot even be below one without \(Y\ge m^{3-o(1)}\) in that regime. It is the use of this single unsigned trace that incurs this price. The inequality says nothing comparable about the true left side.

## Not done

**GAP.** The count is a lower bound at one-step energies down to order \(\beta^{-1/2}\). The relevant physical energies are of order \(1/m\) in these units. The argument neither supplies an upper count there nor prevents the thermal threshold on the native family. It does not prove a continuum gap.
