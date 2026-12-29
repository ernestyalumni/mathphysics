# YM-SEED71qvzg. A shrinking interval for the signed response at a Wilson cut

## Result

Use the isotropic fundamental SU(2) transfer on spatial sides \(2m\), with \(m\ge\beta\to\infty\). In the ordered plaquette coordinates of §1, insert the spherical Poisson kernel at a cut, with time \(tj\) on coordinate \(j\). Write \(K(t)\) for the log purity cost in (1), so \(K(0)=K_m\).
For \(L=\beta^{1/1000}\) the paper estimate is
\[
 \boxed{\quad \sup_{t\sqrt\beta\ge L^{-1}} K(t)\le C L^{-13},
 \qquad \int_{t\sqrt\beta\ge L^{-1}} |K'(t)|\,dt\le C L^{-2}.\quad}
\]
The estimate uses a relative Gaussian comparison for growing lists on **both** ends of the open Wilson cylinder. It localizes the unpaid response to scales below the displayed window. It places no upper bound on \(K_m\) by itself.

## Labels

**Conjectured** pending independent review. **Source-claims** for the transfer, one-face comparison and strip inputs adapted below. Three author-side readers checked the proof or its component estimates and contributed the rotated transfer argument, the two-normalizer estimates and the tests for the missed interval. Paper only. No numerical experiment or formal verification.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in SEED71qvzf-spectral-cubature SEED71qvze-thermal-cubature \
         R552ch-wilson-seam SEED60-rotation R137-thermal-seam-response \
         R276-commutator-filter SEED71qvy-native-scale
do
    git show 77f770ac9:"$N/YM-$f.md" | grep -n '^#'
done
~~~

### 1. Two positive integrals

Write \(N=(2m)^3,\ n=2N+1\). Use probability Haar throughout. Take \(T\) in SEED71qvzf §1 on the spatial slice after fixing the tree of ordered coordinate paths from zero in the nonwrapping cube. The transfer includes both half magnetic weights and integrates the temporal links. It is positive semidefinite with a strictly positive smooth kernel. The nonzero spectrum and trace powers are those of the full projected transfer.

Use the spatial part of SEED71qvze §1. After tree fixing, replace the \(2N+1\) chords by \(2N-2\) actual based plaquette quaternions and three free wrap links. For an ordinary nontree edge in axis \(i\), take the last later axis with positive base coordinate, step back one unit along that axis and use the square there. The two later-axis links are tree links. Solve in increasing base sum. For each wrapping direction use a transverse tree of predecessor squares, leaving the root wrap link free. Each solved edge occurs exactly once in its own square, so this is a smooth triangular change preserving product Haar. The variables keep all three colors. Order the ordinary pivots by base sum with fixed ties, followed by the wrapping pivots and finally the three free links. This order for the smoothing is independent of the order used for inversion. The first \(k=\lceil L^{20}\rceil\) have root paths in a box of radius \(O(k)\), for all sufficiently large \(\beta\).

Let \(W\) on product harmonics have eigenvalue \(\sum_{j=1}^n j\ell_j\), where \(\ell_j\) is spherical degree on the unit three-sphere. Put \(S_t=e^{-tW},\ C_m=T^m\) in these variables, and
\[
 B_t=S_{t/2} C_m S_{t/2},\qquad
 K(t)=2\log\operatorname{Tr} B_t-\log\operatorname{Tr} B_t^2 .
 \tag{1}
\]
In particular \(K\ge0\). At zero this is \(2\log Z_m-\log Z_{2m}\) at the **same** spatial size and coupling. For \(t>0\),
\[
 -K'(t)=2\left(\frac{\operatorname{Tr} WB_t}{\operatorname{Tr} B_t}
               -\frac{\operatorname{Tr} WB_t^2}{\operatorname{Tr} B_t^2}\right).
 \tag{2}
\]
Both means are nonnegative, and equal in the rank-one case. The formula follows by differentiating the two traces, cyclically. Contrast R276 (1)–(3), which uses heat at opposite seams of a half-period operator and bounds an angular speed. Here the response is a difference on a full-period operator. It differentiates in smoothing time at **fixed** bare coupling.

For \(r=e^{-tj}\) the one-site kernel is
\((1-r^2)/(1-2r X_j\cdot Y_j+r^2)^2\). Indeed the degree \(\ell\) kernel is \((\ell+1)\sin((\ell+1)\theta)/\sin\theta\) at angle \(\theta\), by the central SU(2) character expansion, and the geometric series gives the formula. Divide by the product of the maxima, which cancels from (1). Write \(x=\sqrt\beta\,t,\ c_j=1-X_j\cdot Y_j\) and
\[
 R_x(X,Y)=\prod_{j=1}^n\left(1+\frac{c_j}{\cosh(tj)-1}\right)^{-2}.
\]
With \((X,Y)\) the two terminal spatial arrays on one **open** cylinder of length \(m\), their density is \(C_m(X,Y)/\int C_m\). A prime denotes an independent such cylinder. Exactly
\[
 A(x)=E R_x(X,Y),\quad B(x)=E R_x(X,Y')R_x(X',Y),\qquad
 K(t)=2\log A(x)-\log B(x).
 \tag{3}
\]
This follows by writing out both traces. The two arms in \(B\) have the original open law before multiplication by the two seam factors. In particular no independent replacement of the ends of one arm has yet been made. Both \(A,B\) increase to one.

### 2. Ordinary open estimates

In the original variables a plaquette \(f\) has weight \(\exp[-b_f c_f]\) with \(c_f=1-\operatorname{Re} U_f\), \(b_f=\beta\) except for \(b_f=\beta/2\) on tangential faces of the two ends. For any one face, and for a straight width-one strip of \(r\le 2m\) consecutive faces along a spatial axis, we use
\[
 E e^{b_f c_f/2}\le 2^{3/2},\qquad
 \|1-U_f\|_p\le C\sqrt{p/\beta},\qquad
 \|1-U_{\partial\mathrm{strip}}\|_p\le C\sqrt{pr/\beta}
 \quad(p\ge2).
 \tag{4}
\]
Here the norm of a quaternion is Euclidean. We give the boundary checks since periodic time cannot be assumed on this cylinder.

Take a spatial axis of \(f\) as transfer time. All transverse weights and the vector of crossing couplings repeat in this direction of length \(2m\). The original time direction in the transverse graph is an interval. In R552ch §1 the electric operator with normalized central face weights is a product of convolutions followed by the site projection. Reducing the selected crossing coupling from \(b_f\) to \(b_f/2\) reduces this operator in positive order. Indeed its one-edge multipliers are \(I_{\ell+1}(b)/I_1(b)\), increasing by the consecutive ratios. For integer \(j\ge1\), \(I_{j+1}(b)/I_j(b)\) is the mean of \(u\) under the weight \(e^{bu}(1-u^2)^{j-1/2}\) on \([-1,1]\), by expanding the integral and differentiating its log. Its derivative is a variance. Sandwich both operators by the identical transverse half weights. The trace with one reduced step decreases by positivity of the other \(2m-1\) steps as a power of one operator. Undoing the one normalization costs at most \(2^{3/2}\) by rescaling \(c\) in the Haar integral with density proportional to \(\sqrt{c(2-c)}\). This proves the first two estimates.

For the strip use its long spatial axis as transfer time in SEED60 §§1–4. In the common temporal frame the squared ambient crossing distance has diagonal coefficient \(b_e\in[\beta/2,\beta]\) per transverse edge, fixed over these steps. The Gaussian Fourier sandwich of SEED60 (3) uses covariance \(\operatorname{diag}(b_e I_4)\), which commutes with site rotations. The transverse magnetic multiplier remains identical at each step. More explicitly, a shift \(h\) of the difference gives the kernel \(K_0^{1/2} C_h K_0^{1/2}\) with \(\|C_h\|\le1\) by inserting the unit-modulus Fourier phase between the two Gaussian features. For a common source \(u\) on the one active edge in \(r\) steps, rotate its shifts by the site heat walk of SEED60 (5), at fixed heat parameter \(1/8\) divided by \(2m\) per step. Undo the mean rotation on each shift so its mean is \(u/b_e\), with squared norm at most \(C|u|^2/b_e^2\). Jensen costs \(\exp(Cr|u|^2/\beta)\). In the remaining shifted integral the relative site rotations telescope, leaving \(r-1\) heat factors and one closing projected power. Schatten Hölder as in SEED60 (6) bounds the ratio by the fixed one-site heat supremum squared, since just two sites are marked. This argument only uses a static transverse graph and the commuting crossing metric. The telescoped difference is the difference of the two transverse endpoint links transported along the strip, of norm \(|1-U_{\partial\mathrm{strip}}|\). The four scalar exponential bounds imply the last estimate in (4).

### 3. Relative error before the Gaussian replacement

Use \(x\ge L^{-1},\ p=L^2,\ \delta=\beta^{-1/2}=L^{-500}\). The constants below are absolute for sufficiently large \(L\). The choice of powers leaves slack. A weight \(0<h\le1\) with \(E[-\log h]\le C L^2\) gives
\[
              E_h|V|:=\frac{E h |V|}{Eh}\le (Eh)^{-1/p}\|V\|_p
                        \le C'\|V\|_p.                        \tag{5}
\]
This holds along logarithmic interpolation between any two such weights. In particular, the absolute difference of the logs of their means is at most \(C'\) times the \(L^p\) difference of the log weights. Integrate the derivative of the log normalizer to see this.

In either expectation in (3), \(\|\beta c_j\|_p\le Cp\) on every pivot by (4), even under cross pairing, by comparison to the identity. The three last coordinates use \(c_j\le2\). Thus the mean cost of either negative log weight is at most \(Cx^{-2}(1+\beta/N^2)\) by \(\cosh y-1\ge y^2/2\). Dropping all \(j>k\) changes each log normalizer by at most
\[
                 Cx^{-2}(p/k+\beta/N^2)\le C L^{-16}          \tag{6}
\]
by (5). This price is taken under the original open laws, including the three winding variables.

In each remaining factor put \(F_j=\sqrt\beta\,\operatorname{Im} X_j\) and use the same convention for the paired \(F'_j\), regardless of the arm. Replace the factor by
\[
           \left(1+\frac{|F_j-F'_j|^2}{x^2 j^2}\right)^{-2}.     \tag{7}
\]
The real component contributes exactly \(\tfrac\beta2(\operatorname{Re} X_j-\operatorname{Re}Y_j)^2\) to \(\beta c_j\) beyond \(\tfrac12|F_j-F'_j|^2\). This remainder is \(O(p^2/\beta)\) in \(L^p\). Also \(0\le 2/y^2-1/(\cosh y-1)\le C\) by Taylor expansion at zero and boundedness away from zero. The log is Lipschitz on \([1,\infty)\), giving total log-normalizer error \(C(x^{-2}p^2+kp)/\beta\) by (5). No choice of a sign from an imaginary coordinate was made.

Let \(h\) denote the resulting product (7) on one arm or the crossed product on two arms. Each scalar coordinate \(i\) of an input \(F_j\) belongs to just one paired factor. Use \(a_i=L/j\) with multiplicities bounded by twelve per j. Direct differentiation gives
\[
 |\partial_i h|\le C a_i h,\qquad
 |\partial_{ij'} h|\le C a_i a_{j'} h,\qquad \sum_i a_i\le C L\log L .
 \tag{8}
\]
In (8) the index \(j'\) denotes another scalar coordinate. We bound the relative error for these two particular positive integrands. A total variation claim for the entire list is unnecessary.

### 4. A finite Gaussian comparison on two free ends

Put \(M=\lceil L^{100}\rceil,\ r=\lceil L^{32}\rceil\). In boxes of radius \(5M\) about each end root unwrap the three spatial coordinates, and use inward depth \(s\ge0\) at either end. At the far end take inward links to be the inverses of the corresponding positive-time links, with mixed faces oriented using this inward coordinate. Inversion preserves product Haar and the action uses real plaquette parts. The two end boxes in one arm are disjoint and avoid the opposite boundary by \(m\ge\beta\). Within each patch take signed coordinate paths from the root, spatial first in the tree order and depth last. They agree with the actual paths for the first \(k\) pivots. Work in the raw integral before changing any variables. Write \(g_v\) for the path product to \(v\), \(U'_e=g_v U_e g_w^{-1}\) for the framed link from \(v\) to \(w\), and use the face holonomy in that frame for \(F_f=\delta^{-1}\operatorname{Im} U'_f\). Orient the tangential components as the chosen pivot faces, using a common increasing-axis convention at every site. If necessary choose that orientation and the lower corner when defining the pivot variables in §1.

For any \(q\ge2\) and any individual link in these patches,
\[
       \|1-U'_e\|_q\le C M\delta\sqrt q,\qquad
       \|F_f\|_q\le C\sqrt q .                                   \tag{9}
\]
Move the final step of the path through the later coordinate runs. At most \(CM\) elementary swaps of perpendicular steps and cancellations are needed. Each swap costs the chord of one plaquette up to rotations and inversion. This proves (9) from (4), also at negative coordinates.

Use the ordinary lattice curl \(d_1\) and face-to-cube differential \(d_2\) with incidence signs, on the **full** lattice for the next definition. Write stars for counting-measure adjoints. On faces let
\[
 D=d_1d_1^*+d_2^*d_2,\qquad Q=I-D/16,\qquad
 \Gamma=2\sum_{\ell=0}^{M-1} Q^\ell d_1 d_1^*/16.                \tag{10}
\]
The symbol of \(d\) is exterior multiplication by the vector of forward differences. Its anticommutator with its adjoint is the squared vector norm times identity. Hence \(D\) is the nonnegative scalar lattice Laplacian on each component, and \(Q\) is the lazy walk with holding probability \(1/2\) and mass \(1/16\) on each neighbor. The multipliers in (10) commute and \(0\le d_1d_1^*\le D\), so \(0\le\Gamma\le 2I\).

For each end and color use the restriction of \(\Gamma\) to the selected tangential faces at depth zero as the covariance of a centered Gaussian. All copies, ends and colors of the Gaussian are independent. Call the resulting vector \(G\), independent of all Wilson fields. We will show
\[
                |\log E h(F)-\log E h(G)|\le C L^{-13}.          \tag{11}
\]
Only the \(k\) selected faces per end are arguments of \(h\). The surrounding faces in the proof below are auxiliary fields and need no joint Gaussian approximation.

Put \(V=\sqrt\theta F+\sqrt{1-\theta}G,\ 0<\theta<1\), and \(Z=E h(V)\). The variances of the coordinates of \(V\) are bounded by (4) and (10), so (5) applies uniformly by summing \(C/(xj)^2\). For a **fixed** scalar argument index \(i\), form on its end and color the two arrays
\[
 H_f=\frac{E[F_f\,\partial_i h(V)]}{Z},\qquad
 B_f=\sqrt\theta\,\frac{E[\partial_{if} h(V)]}{Z} .              \tag{12}
\]
In the first array take the indicated color of the face. Extend the second by zero off the selected faces of this end and color. The derivative index \(i\) does not move with \(f\). Thus \(|H_f|\le C a_i\sqrt p\).

#### The two incidence equations

On the actual half-lattice patch with only cells in \(s\ge0\), put \(W_b=1/2\) for depth-zero tangential faces and 1 elsewhere. In the radius \(3M\) patch the following errors are uniform per entry:
\[
 |d_2 H|\le C a_i\delta M^2 p,\qquad
 |d_1^*(W_b H)-d_1^* B|\le C a_i\delta M^2 p.                   \tag{13}
\]
Here and below an incidence estimate is evaluated only where the relevant cells are in the patch or at the actual free surface.

For the first equation, on each face expand the product of the four framed links at the identity. Subtract the signed sum of their imaginary vectors. The error is bounded by a constant times the sum of the four squared chords, also for inverted links. Applying \(d_2\) kills the linear term exactly. Equations (5), (8), (9) then prove the stated bound.

For the second equation vary one raw edge \(e=(v,w)\) by left multiplication with \(g_v^{-1}\exp(u\delta b)g_v\) at zero, where \(b\) is the chosen imaginary unit of norm one. If the root path to \(v\) uses the edge then it ends with its inverse. In that case the tangent is a right variation with coefficient obtained from the shorter path, independent of \(U_e\). Otherwise it is a left variation with coefficient independent of \(U_e\). In either case the vector field is Haar divergence free. Write \(\mathcal D_e\) for this derivative. It changes no other raw link.

In the derivative of the action \(\mathcal S=\sum b_f c_f\), the term from an incident face is its signed scaled imaginary vector dotted with the generator transported to the face base, times \(W_b\). For negative traversal the prefix includes the inverse edge. The generator in the framed variables differs from \(b\) by at most \(C\sum_{e'\in f}|1-U'_{e'}|\) because the prefix has length at most four. Hence
\[
  \|\mathcal D_e\mathcal S-(d_1^*W_b F)_e\|_p\le C M\delta p.
\]
For each selected scalar coordinate \(l\), differentiating its face product inserts the same signed generator, with error in \(L^p\) at most \(CM\delta\sqrt p\). Differentiation of its root frame adds a commutator bounded by \(C\delta |F_l^{\rm vec}|\), with the full three-vector on that face. Indeed the path contains the varied edge at most once, and conjugation differentiates only the imaginary part. Consequently
\[
 \|\mathcal D_e F_l-(d_1)_{le}\|_p\le CM\delta\sqrt p,
\]
where the incidence is zero for other colors and outside the same end. There is no variation on the other end or the other cylinder. Apply Haar integration by parts to \(\partial_i h(V)\) and divide by \(Z\). By (8) the derivative errors are weighted by \(C a_i\sum_l a_l\). Since \(\sum_l a_l\le CL\log L\), (5) gives the second bound in (13).

#### Reflection and a quantitative remainder

Extend \(H\) evenly in depth on tangential faces and oddly under \(s\mapsto-s-1\) on faces using the normal bond from \(s\) to \(s+1\). On the full patch use \(2B\) supported at zero. Then
\[
             D H = d_1 d_1^*(2 B)+O(a_i\delta M^2p).             \tag{14}
\]
Indeed a tangential edge at zero receives twice the half-space divergence, since its on-plane terms had weight \(1/2\) and the normal terms reflect in pairs. For all other edges the source divergence is zero. Cubes on the negative side are reflected cubes with the corresponding orientation, and none has depth zero strictly inside. Apply the full differentials to (13), which costs bounded incidence multiplicities. This is the reason for the factor two in (10).

Iterating (14) gives, at the particular face index \(i\),
\[
       H_i=(\Gamma B)_i+(Q^M H)_i+O(a_i\delta M^3 p).           \tag{15}
\]
All walk paths in this calculation stay well inside the patches. The remaining term is tangential. For any row of \(r\) adjacent parallel tangential faces along one of their two axes in the relevant patch,
\[
 \left\|\frac1r\sum_{\rm row} F_f\right\|_p
 \le C\left(\sqrt{p/r}+\delta M^2p\right).                       \tag{16}
\]
Transport each of the \(r\) plaquettes along one side of the strip to a common base. Their ordered product is the strip boundary by cancellation of the shared edges, with a consistent choice of order. In the rooted variables each conjugating path has \(L^{2p}\) chord at most \(Cr M\delta\sqrt p\) by (9). The change to the scaled vector average costs \(Cr M\delta p\). In a product of unit quaternions, the difference between the product minus one and the sum of factor differences has norm at most the sum of pairwise chord products, by prefix telescoping. Here the scaled average therefore costs another \(Cr\delta p\). Apply the strip part of (4) to the product to get (16).

Translating \(Q^M\) along one tangent by \(j\) costs \(Cj/\sqrt M\) in \(\ell^1\). To see this, choose one of four axes independently per step, and on it hold with probability \(1/2\) or move by either sign with probability \(1/4\). Given the axis choices there are \(l\) steps in the selected direction. Their displacement is a centered binomial of order \(2l\), with unit translation cost at most twice its peak, \(C/\sqrt{1+l}\). The probability of \(l<M/8\) is \(O(1/M)\) by the variance bound. Average the translations over the strip, use (16) with the same factor \(\partial_i h(V)\) throughout, and use (5) and (8). This gives
\[
 |(Q^M H)_i|\le C a_i\left(\sqrt{p/r}+\delta M^2p+r\sqrt{p/M}\right)
             \le C a_i L^{-15}.                                \tag{17}
\]
The three exponents before the factor \(a_i\) are \(-15,-298,-17\). The accumulated local error in (15) has exponent \(-198\).

Finally Gaussian integration by parts, also valid for singular covariance by a linear image, gives
\[
 \frac{d}{d\theta}\log Z=
        \frac{1}{2\sqrt\theta}\sum_i [H_i-(\Gamma B)_i],
\]
where each summand uses its own arrays (12). Equations (15)–(17) and (8) bound the derivative by \(C\theta^{-1/2} L^{-14}\log L\). The endpoint limits follow by bounded convergence and positivity. Integration proves (11).

### 5. What cancels in the signed response

The Gaussian comparison uses the same end covariance for a single copy and for either copy in the crossed integral. The two ends of a Gaussian arm are independent. Consequently the Gaussian value of the second expectation in (3), using the products (7), is exactly the square of the first. The logarithms cancel. Equations (5)–(7) and (11) now give
\[
                     0\le K(x/\sqrt\beta)\le C L^{-13}
                         \quad(x\ge L^{-1}).                      \tag{18}
\]
This uses the signed contrast. Neither individual partition ratio had to be close to one.

For the derivative bound let \(\partial=x\,d/dx\). At one factor put
\[
     y=xj/\sqrt\beta,\quad v=\frac{c_j}{\cosh y-1+c_j},
     \quad a=y\coth(y/2),\quad s_j=2av.
\]
Then \(\partial\log R_x=\sum_j s_j\) and
\(\partial s_j=s_j(1-y/\sinh y-a(1-v))\).
Both \(|s_j|\) and \(|\partial s_j|\) are bounded by \(C c_j/y^2\) since
\(y^2(a+a^2)/(\cosh y-1)\) is bounded on the positive line. For the two products in (3), the sum of these majorants has \(L^{2p}\) norm at most \(Cx^{-2}(p+\beta/N^2)\le C L^4\). Thus (5) bounds the second log-scale derivative of either log expectation by \(C L^8\), using the expected derivative of the score plus its variance. A forward difference in \(\log x\) of size \(L^{-21/2}\) in (18) yields
\[
          |\partial K(x/\sqrt\beta)|\le C L^{-5/2}\qquad(x\ge L^{-1}).
\]
Integrate on \(L^{-1}\le x\le L\). Above \(L\), monotonicity of the two integrands in (3) and the mean cost in §3 bound the remaining variation by
\(-2\log A(L)-\log B(L)\le C L^{-2}\). Since \(L^{-5/2}\log L=O(L^{-2})\), this proves the result.

### 6. A tensor bound and the other endpoint

For any fixed \(t>0\), let \(\Pi_D\) keep all product harmonics of weighted degree at most \(D\), with integer \(D\ge1\). The rank is at most
\[
     e^{uD}\prod_{j\ge1}\frac{1+e^{-uj}}{(1-e^{-uj})^3}
                 \qquad(u>0).
\]
In particular it is at most \(\exp(C\sqrt D)\), since the log of the product is at most \(4\sum_{l\ge1}1/[l(e^{ul}-1)]\le C/u\). Each retained coordinate of the tensor has degree at most \(\lfloor D/j\rfloor\). The omitted trace fraction of \(B_t\) is bounded by
\[
 b_D=\frac{\operatorname{Tr}((I-\Pi_D)B_t)}{\operatorname{Tr}B_t}
 \le e^{-tD/2}\frac{\operatorname{Tr}B_{t/2}}{\operatorname{Tr} B_t}
 \le \exp(-tD/2+C/t).
 \tag{19}
\]
The first inequality uses nonnegative harmonic diagonal entries of \(C_m\). For the second, bound the numerator kernel \(S_{t/2}\) by its maximum and retain the constant term in the denominator trace, equal to \(\int C_m>0\). Hence \(D\ge C'/t^2+2\log(1/\epsilon)/t\) suffices for \(b_D\le\epsilon\). This covers all omitted multiplicities. At the proved endpoint \(t=1/(L\sqrt\beta)\) the rank bound at fixed accuracy is \(\exp(O(\beta^{1/2+1/1000}))\), independent of the larger spatial volume.

For \(P=\Pi_D\), the normalized purity of \(PB_tP\) times \((1-b_D)^2\) is a lower bound for \(e^{-K(t)}\) by Hilbert–Schmidt compression. The difference is at most \(2b_D\), since the lost squared norm is at most \(2\operatorname{Tr}((I-P)B_t^2)\le 2\|B_t\|\operatorname{Tr}((I-P)B_t)\) before normalization. Each retained entry, divided by \(\int C_m\), is the open-law expectation of two basis functions on the two ends times their explicit smoothing multipliers. This counts external tensor indices. It supplies no efficient method for producing independent open-cylinder draws or contracting the interior.

Here is a crude rigorous initial interval for (2). Inverse substitution of ordinary pivots gives each ordinary chord as a word of length \(O(m)\). The wrapping recurrence uses a path of \(O(m)\) transverse edges in a coordinate tree, with two ordinary chords per step. Use this choice for all wrap trees. Thus every reconstructed link uses \(O(m^2)\) letters. At one cut in the periodic law of length \(h=m\) or \(2m\), let \(D_{jb}\) be a left derivative along an imaginary unit at pivot or wrap variable \(j\), and \(S_-,S_+\) the two first derivatives of log weights from the adjacent sides, with half magnetic terms included. Then
\[
 \frac{\operatorname{Tr}((-D_{jb}^2)T^h)}{Z_h}
  = E_h S_-S_+
  \le \tfrac14 E_h(S_-+S_+)^2
  = \tfrac14 E_h D_{jb}^2\mathcal S
  \le C\beta N m^4 .                                            \tag{20}
\]
The first identity follows by integrating by parts in the kernel diagonal, differentiating the two arguments separately. No face meets both open ends. This is the zero trial version of R137 (5)–(6) in product Haar coordinates. The second equality uses the periodic Haar derivative. Each of \(O(N)\) incident faces is a product of \(O(m^2)\) factors along this variation with derivatives through order two bounded per factor. The crude bound is pointwise on the action Hessian.

The spherical degrees satisfy \(\ell_j^2\le\ell_j(\ell_j+2)\), the one-site Laplacian eigenvalue. Summing three directions in (20) and using Cauchy–Schwarz gives \(C\sqrt{\beta N}m^2 n^2\) as an upper bound for either mean in (2) at zero. Each mean is nonincreasing in \(t\). Indeed the generating sums for the two traces are \(\sum_i e^{-t w_i} C_{ii}\) and \(\sum_{il}e^{-t(w_i+w_l)}|C_{il}|^2\) in a real harmonic basis, with \(w_i\) the total weighted degree and \(C_{il}\) entries of \(C_m\). The means are the negative log derivatives divided by one and two, respectively. Smoothness gives finite moments at zero, also by (20). Thus
\[
     \int_0^{m^{-11}/\sqrt\beta}|K'(t)|\,dt\le C m^{-3/2}.       \tag{21}
\]

### 7. A finite signed test

Write \(J=[m^{-11},L^{-1}]\) in \(x\) coordinates. Let \(s(X,Y)=\sum_j s_j\) from §5. For \(x\in J\) set
\[
 \mathcal R(x)=E_{B,x}\big[s(X,Y')+s(X',Y)\big]
                         -2 E_{A,x}s(X,Y),                      \tag{22}
\]
where both expectations use their own normalized positive tilts in (3). Exactly \(\mathcal R=-\partial K\). Consequently
\[
       \left|K_m-\int_J\mathcal R(x)\,\frac{dx}{x}\right|
                       \le C(m^{-3/2}+L^{-13}).                 \tag{23}
\]
For the signed integral the endpoint value (18) suffices. The absolute response outside \(J\) costs \(O(m^{-3/2}+L^{-2})\).

For a finite discretization, \(s_j\) and \(\partial s_j\) are uniformly bounded even as \(x\) decreases to zero. Use \(v\le1\) for \(y\le1\), and exponential decay of \(v\) beyond one. Thus \(|\partial\mathcal R|\le C n^2\) by the same variance formula. A log mesh of maximum step \(\eta\) costs at most \(C n^2\eta\log(m^{11}/L)\) besides the integrated errors of the tilted means. This is a resolution bound. A measurement would still need validated normalization, sampling and errors.

For example, on a return as in SEED71qvy with \(m/J_{\rm phys}\) bounded, where \(J_{\rm phys}\) denotes the lattice scale called \(J\) there, a strict limiting upper margin below \(61/1000\) in (23) along sufficiently frequent systems gives the thermal premise at those systems. The companion R471c proposes an active-band test. Here its proof takes one line. It suffices to charge only \(\mathcal R_+\) on the subset where \(61/2000\le K(t)\le61/1000\), with a strict limiting bound below \(61/2000\). Indeed clip \(K\) to this band, start at the smoothed end and integrate toward zero. The omitted intervals have vanishing variation. Neither assertion about the interior integral follows from (18).

### 8. A control with many small omitted channels

The issue for this choice of smoothing can occur even with analytic positive one-step kernels on the very same product of spheres. Take \(N\) coordinates indexed \(N+1,\ldots,2N\), using the constant kernel on every other coordinate. On each active coordinate put the one-step kernel proportional to
\[
          \cosh[\kappa(\operatorname{Re}X+\operatorname{Re}Y)] .
\]
This is a sum of the two outer products of the corresponding cosh and sinh functions. The normalized eigenvalues are \(1,\rho\), where
\(\rho=(J(2\kappa)-1)/(J(2\kappa)+1)\) and \(J(b)=\int e^{b\operatorname{Re}X}dX\). Take \(\rho^m=c/N,\ c=1/25\). This choice exists by continuity and strict increase. It has \(\kappa\sim(\log m)/2\), since \(J(2\kappa)\sim 2m/\log(N/c)\) and \(J(b)\asymp e^b b^{-3/2}\) for large b by the same Haar integral as in §2.

At zero smoothing,
\[
 K(0)=N\left[2\log(1+c/N)-\log(1+(c/N)^2)\right]\to 2c>61/1000.
\]
At positive smoothing the normalized even and odd eigenfunctions stay orthogonal after applying \(S_{t/2}\). The squared norm of the odd one is at most \(e^{-tj}\). The squared norm of the even one is bounded below by its constant coefficient squared, at least \(2/(1+J(2\kappa))\). Thus \(K(t)\le c(1+J(2\kappa))e^{-tN}\). At a scale label \(\beta=\log m\) this vanishes throughout the range of (18). Even the integral of the absolute derivative there vanishes. Indeed each ratio of odd to even squared norms is a quotient of two decreasing functions. On \(t\ge t_0\) its variation is at most \(2e^{-t_0N}(1+J(2\kappa))/2\) by the product rule with the reciprocal even norm squared. Multiply by \(c/N\), use the bounded derivative of the two-level cost on that range and sum.

This example shows how a nonzero missing integral can coexist with a vanishing outer variation and small individual excited ratios. It changes the action and has no force as a lower bound on the Wilson transfer.

## Not done / not checked

**GAP:** No bound below the required threshold is proved for (22) on the intervening interval. The number of resolved pivots in the relative Gaussian comparison is small compared with the spatial volume. No claim about simultaneous Gaussian replacement of the entire slice follows. The estimate is for the stated anisotropic smoothing in the stated coordinates. It does not estimate an integral in the bare coupling of a separately defined swap score. No continuum mass gap, attachment, seed value, performance measurement or automatic convergence at arbitrary smoothing times is claimed.

## Resume here

Check (13) at the actual boundary and the tilted strip average in (17) first. For a physical test, retain the two separate normalized laws in (22) on a **common** log scale. A bound on the difference restricted to the active band in §7 would suffice. A bound on a fixed number of smooth positive times cannot pay that difference.
