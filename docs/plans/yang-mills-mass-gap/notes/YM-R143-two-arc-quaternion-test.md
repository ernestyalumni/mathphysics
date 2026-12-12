# YM-R143 addendum. Two temporal arcs in fundamental SU(2)

## Result

Consider the untwisted periodic fundamental \(\mathrm{SU}(2)\) Wilson action at a single inverse coupling \(\beta\ge0\). For any integer \(m\ge1\) put \(N=2m\),
\[
 X=Z_\beta(m,N,N,N),\qquad
 Y=Z_\beta(N,N,N,N),\qquad R=X^2/Y.
\]
On the **long** cube let \(w=W(N,m)\) be the expected real normalized trace of a rectangle winding once around a spatial direction and extending halfway around time. Then
\[
 \boxed{\displaystyle
 R\le 53/50\quad\Longrightarrow\quad
 w\le \frac{R-1}{3}
       +\sqrt{\frac{1+(R-1)^2(R+1/R)}{3}} <\frac35.}                \tag{1}
\]
The proof tests the midpoint law with real traces of short products of winding matrices. It then compares the *same* three windings using each of the two temporal arcs to the midpoint. The relative conjugation is by a full temporal winding. The symmetry exchanging this winding with a spatial one enters the estimate.

Assuming the paper comparison \(W(N,m)\ge (1-\varepsilon)^{2m^2}\) of YM-R146, with \(\varepsilon\) the mean price of a single plaquette on that cube, the six-percent strip therefore requires
\[
  h:=1-(1-\varepsilon)^{2m^2}>\frac25,\qquad
  m^2\varepsilon>m^2\left[1-(3/5)^{1/(2m^2)}\right]
      \ \ge\ 1-\sqrt{3/5}.                                          \tag{2}
\]
No convergence of the holonomies, control of the spatial commutators, or weak-coupling asymptotic is needed for (1).

## Labels

**Conjectured under the program's truth standard.** Two independent mathematical readings accepted the finite derivation with the dependencies detailed below. The midpoint comparison is recalled below. The area input to (2) is separate. No human expert acceptance, kernel check of this addendum, or lattice data are claimed.

## Evidence

### 1. The two laws and positivity

Write \(dx\) for product probability Haar measure on spatial slices. Let \(L=T^m\) be the real gauge-averaged Wilson transfer kernel over \(m\) steps. The short first-slice law and the long joint law at times \(0,m\) are respectively
\[
 d\mu(x)=L(x,x)\,dx/X,\qquad
 dP_2(x,y)=|L(x,y)|^2\,dx\,dy/Y .
\]
They follow by splitting the periodic integral into arcs, including direct diagonal integration at \(m=1\). At short period one a mixed plaquette for the edge \(uv\) is \(x_{uv}g_vx_{uv}^{-1}g_u^{-1}\), with both spatial links read from that same slice and independent Haar time links \(g\) at the sites before weighting. The continuous scalar kernel is positive semidefinite on every finite set. Before projecting, the one-step kernel is a product of exponential Gram kernels for the links and one half-weight at each endpoint. Its simultaneous gauge invariance makes averaging one argument over the site gauge group equivalent to averaging both independently. This gives positivity of the projected kernel. Convolution powers preserve positivity. These are the finite comparisons of `YM-R143-winding-strip-obstruction.md`, equations (2) and (3).

The two-point minor gives \(P_2\le R\,\mu\otimes\mu\), hence \(R\ge1\). Also \(|L|^2\) is a positive semidefinite kernel by the Schur product. In particular for any continuous real slice function \(f\),
\[
 \mathbf E_{P_2} f(x)f(y)\ge0 .                                      \tag{3}
\]
For example take independent Haar samples \(x_1,\ldots,x_n\) as an integration identity. The expectation of \(n^{-2}\sum_{i,j} f(x_i)|L(x_i,x_j)|^2 f(x_j)\) is nonnegative. The off-diagonal part gives \((1-1/n)Y\mathbf E_{P_2} f(x)f(y)\), and the diagonal contribution vanishes by boundedness. This argument uses raw products. This positivity will allow us to discard specific off-diagonal terms of a Gram test.

### 2. Which correlations the strip controls

Use unit quaternions, writing an element as \((a,b)\in\mathbb R\oplus\mathbb R^3\). The scalar part \(a\) is half the matrix trace. In particular
\[
 \tfrac12\operatorname{Re}\operatorname{tr}(q^*p)
    = a_q a_p+b_q\cdot b_p,\qquad
 D(q,p)^2=\|q-p\|_{\rm F}^2/2=2(1-a_q a_p-b_q\cdot b_p).
\]
The Wilson price of \(q^*p\) is \(D(q,p)^2/2\), equal to the squared distance \(\rho^2\) used in YM-R146.

On the long cube let \(U_i=(a_i,b_i)\) be the straight spatial windings based at one vertex at time zero, \(1\le i\le3\). Use the matching base vertex at time \(m\) to get \(U_i'\). Denote the forward temporal transport between the vertices by \(C_+\) and put
\[
 V_i=C_+U_i'C_+^{-1}=(c_i,d_i).
\]
Conjugation is a common rotation of the three vectors, so all scalar parts and pair dot products on the upper slice are unchanged. In what follows expectations are under the **long** law, unless a different law is indicated. Define
\[
 \begin{aligned}
 A&=\mathbf E a_i^2=\mathbf E c_i^2, &
 D_0&=\mathbf E |b_i|^2 |d_i|^2,\\
 S&=\mathbf E a_i c_i, &
 P&=\mathbf E (b_i\cdot b_j)(d_i\cdot d_j)\qquad (i\ne j).
 \end{aligned}
\]
Spatial permutation and time translation invariance give these common values. All four quantities are expectations of slice functions under \(P_2\). The temporal paths in \(w,B,M\) below require the full law. By (3), \(S,P\ge0\).

We claim that
\[
                 R\ge1+3S+\tfrac52 P .                               \tag{4}
\]
For each bit vector \(u\in\{0,1\}^3\) form \(H_u=U_1^{u_1}U_2^{u_2}U_3^{u_3}\). Use the real Gram matrix \(G_{uv}=f_{uv}=\tfrac12\operatorname{Re}\operatorname{tr}(H_u^*H_v)\). On the short box the center sign change of one spatial seam on all time slices preserves every plaquette and Haar measure. It negates \(f_{uv}\) whenever those bits differ. Thus \(\mathbf E_\mu G=I_8\). Since \(\operatorname{tr}(G(x)G(y))\ge0\), the law comparison gives
\[
 8R\ \ge\ \mathbf E_{P_2}\operatorname{tr}(G(x)G(y))
       =\sum_{u,v}\mathbf E_{P_2} f_{uv}(x) f_{uv}(y).
\]
Each summand is nonnegative by (3). Count ordered pairs.

* The diagonal contributes 8.
* If only bit \(i\) differs, cancel common prefixes and use cyclic invariance to cancel common suffixes. The resulting half-trace is \(a_i\). There are eight pairs for each \(i\), giving \(24 S\).
* For two differing adjacent bits \(i,j\), the remaining half-trace is \(a_i a_j\pm b_i\cdot b_j\). Each sign occurs four times among the eight pairs. The average product of the lower and upper traces is therefore \(\mathbf E a_i a_j c_i c_j+P\ge P\) by (3). The two adjacent choices give at least \(16P\).
* For differing bits 1 and 3, retain only the four pairs with common middle bit zero. The same sign balance gives at least \(4P\).

This proves (4). The bit count implements an average over the two signs of each relative orientation, used consistently on both slices. In total it retains 52 ordered pairs and drops 4 with a common middle winding and 8 with all three bits differing. No independence of the gauge fields or of the transport errors is used. Dropping the terms with a common middle winding avoids treating a nonadjacent product as if the matrices commuted.

### 3. Averaging the two temporal arcs

Multiply links in path order. The forward rectangle is \(U_i C_+ (U_i')^{-1} C_+^{-1}\), based at time zero. Let \(C_-\) be the backward transport from the original vertex to the same midpoint. The positive full temporal winding based at time zero is \(U_0=C_+ C_-^{-1}\), of scalar part \(a_0\). The negative-arc comparison uses \(U_0^{-1} V_i U_0\). The two rectangles have the same real trace expectation by time reflection. This change of variables sends each reversed temporal link to the inverse of its reflected link, preserves product Haar and only reverses or translates plaquettes inside the real trace. It interchanges the two paths, including at period two. In the latter case the two one-link paths use distinct temporal links.

On \(\mathbb R^3\), let \(O\) be conjugation by \(U_0^{-1}\) on imaginary quaternions. Set
\[
 B=(I_3+O)/2,\qquad M=\sum_{i=1}^3 b_i d_i^{\mathsf T}.
\]
For each \(i\) the positive-arc trace is \(a_i c_i + b_i\cdot d_i\) and the negative-arc trace is \(a_i c_i + b_i\cdot O d_i\). Hence
\[
  3(w-S)=\mathbf E\langle B,M\rangle_{\rm F}.
\]
If \(U_0\) has scalar part \(\cos\theta\), conjugation rotates through angle \(\pm2\theta\), so \(\operatorname{tr}O=4a_0^2-1\). This also follows by expanding quaternion multiplication. Consequently
\[
 \mathbf E\|B\|_{\rm F}^2 = \mathbf E(1+2a_0^2)=1+2A,\qquad
 \mathbf E\|M\|_{\rm F}^2 = 3D_0+6P .
\]
The first equality of expectations with \(A\) uses permutation symmetry of the **long cube** in all four directions. Cauchy–Schwarz in the joint matrix and probability inner product now gives
\[
             w\le S+\sqrt{(1+2A)(D_0+2P)/3}.                         \tag{5}
\]
In particular there is no assumption that \(B\) and \(M\) are independent.

### 4. The fourth moment and constants

Write \(r=R-1\) and \(u=\mathbf E_\mu a_i^2\). Testing \(P_2\le R\,\mu\otimes\mu\) separately with \(1-a_i^2\) on the lower slice and the product \(a_i^2 c_i^2\) on the two slices gives
\[
 1-A\le R(1-u),\qquad \mathbf E a_i^2 c_i^2\le R u^2 .
\]
Thus \(R u\le A+r\), and
\[
 \begin{aligned}
 D_0&\le 1-2A+(A+r)^2/R,\\
 (1+2A)(D_0+2P)
 &\le 1+r^2/R + 2P + 2(r+2P)A -(3-2A)A^2/R\\
 &\le 1+r^2/R+2P+R(r+2P)^2\\
 &= F+[2+4R(r+P)]P,\qquad F=1+r^2(R+1/R).
 \end{aligned}                                                       \tag{6}
\]
The penultimate line uses \(3-2A\ge1\) and completes a square.

Assume \(0\le r\le3/50\). By (4), \(r+P\le 7r/5\le 1/10\). Applying the tangent bound for the square root at \(F\ge1\) in (5)–(6),
\[
 w\le S+\sqrt{F/3}
         +\frac{1+2R(r+P)}{\sqrt{3F}}P
    \le S+\sqrt{F/3}+\tfrac56 P
    \le \tfrac{r}{3}+\sqrt{F/3}.
\]
Indeed \(R\le5/4\) and \(\sqrt3>3/2\) suffice for the coefficient comparison. Finally \(1\le R\le53/50\) implies \(R+1/R\le103/50\), so \(F\le1+(3/50)^2(103/50)<3(29/50)^2\), and \(r/3\le1/50\). This proves (1).

The threshold is sensitive to the exact convention \(50X^2\le53Y\). At \(R=53/50\) the unrounded cap in (1) lies strictly between \(599/1000\) and \(600/1000\), by subtracting \(1/50\) and squaring. At \(R=107/100\) the same expression is greater than \(3/5\), even using only \(F\ge1\), since \(1/3>(3/5-7/300)^2\). Thus this calculation gives no seven-percent version with that trace cap. At \(R=1\) the estimate reaches \(1/\sqrt3\) when the scalar inputs are \(A=S=P=u=0\) and \(D_0=1\). This checks the limitation of the inequalities and makes no assertion that the Wilson measure realizes this tuple.

### 5. Conditional area consequences and scope

Use the full-period rectangle estimate (1) of `YM-R146-periodic-winding.md` only in this paragraph and the area consequences that follow. For \(0\le\varepsilon=1-W(1,1)\le1\) it gives \((1-\varepsilon)^{2m^2}\le w\). Applying (1) proves (2), using the monotonicity of \(x(1-e^{-c/x})\) for \(x\ge1\), \(c=\log(5/3)/2>0\). Its derivative is \(1-(1+c/x)e^{-c/x}>0\). In particular a sequence satisfying the six-percent strip with \(m\to\infty\) must obey
\[
                   \liminf m^2\varepsilon\ \ge\ \tfrac12\log(5/3).
\]
Under this separate area hypothesis, the fundamental two-color estimate (2) improves the threshold \(h\ge(25-3\sqrt{26})/85\) from YM-R146 (6). In the interval from that threshold through \(2/5\) inclusive, this test excludes the strip even when the earlier weighted test in its exact-power form alone does not. The applications have the same comparison of \(m^2\) to the coupling if one uses a separate \(O(1/\beta)\) bound on the plaquette price as proposed in `YM-R144-orbit-pressure.md`. The present argument is specific to the six-percent test, the cube symmetry, and the quaternion representation. YM-R146 also treats other scalar centers and gives a lower bound at all \(h\). Neither conclusion subsumes the commuting-limit lower bound of 4 in `YM-R143-commuting-limit-addendum.md`.

## Not done / not checked

The result only excludes a small ratio in the indicated regimes. A large mean price or a small winding trace cannot certify the strip. There is no proof of a strip for logarithmically growing \(\beta\), of a physical scale relation, or of a mass gap. No quantitative estimate here was checked by the Lean replay of the earlier R143 core.

## Resume here

Check the ordered-pair count in (4), the use of the *relative* temporal transport in (5), and both nonnegative tests of the midpoint law in (6). The finite implication (1) is independent of any plaquette estimate.
