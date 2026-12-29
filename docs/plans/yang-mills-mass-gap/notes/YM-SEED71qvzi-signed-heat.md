# YM-SEED71qvzi. Signed cancellation for heat on the spatial links

## Result

Use the isotropic four-dimensional SU(2) Wilson torus, spatial sides \(2m\), \(m\ge\beta\to\infty\), and the full projected transfer \(T\) on raw spatial Haar as in SEED71qvzh. Write \(C=T^m,\ N=(2m)^3,\ n=3N\). Here
\[
 Y_e=-\Delta_{S^3,e}/\beta,\qquad W=\sum_{e=1}^n Y_e,\qquad
 B_t=e^{-tW/2}C e^{-tW/2},\qquad
 K_H(t)=2\log\operatorname{Tr}B_t-\log\operatorname{Tr}B_t^2 .
\]
The two marked traces have a common first-order term. For \(q=1,2\) and \(t\ge0\), there is an absolute \(a\in[3,9/2]\) such that
\[
\begin{split}
 \left|\log\frac{\operatorname{Tr} B_t^q}{Z_{qm}}+qnat\right|
 &\le C_0 n(\beta^{-1/3}t+\beta t^2),\\
 \int_0^t |K_H'(s)|\,ds
 &\le C_1 n(\beta^{-1/3}t+\beta t^2).                         \tag{1}
\end{split}
\]
Here \(Z_j=\operatorname{Tr}T^j\) at the same spatial size and coupling. At \(t=\beta^{1/4}/n\) each log ratio is \(-qa\beta^{1/4}+O(\beta^{-1/12})\) while the variation of their signed difference is \(O(\beta^{-1/12})\). More generally \(nt=o(\beta^{1/3})\) suffices for vanishing variation. The generator uses **bare spatial links** throughout. The terminal operator is the constant-mode compression, of positive trace and rank one.

This gives a second path for the same signed integral as SEED71qvzg. Section 5 also improves the small-time bound for that paper's **original** Poisson operator. The individual derivatives along the two paths need not agree.

## Labels

**Conjectured** pending independent review. **Source-claims** for the Wilson transfer convention, SEED60 (8), the point-cochain estimates and parallel derivative identities in SEED69. Author-side checks suggested the incidence count, spectral colors and simultaneous moment argument. Paper only.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
git ls-tree -r --name-only 3174d21d7 "$N" | grep -E '/YM-SEED(60-|69-|71qg-|71qvz[egh]-)'
~~~

### 1. A real probability law on one or two harmonic lists

Choose an orthonormal product basis of real spherical harmonics. Denote its labels by i, with eigenvalues \(w_i\) of W. The probabilities
\[
             p_1(i)=C_{ii}/Z_m,\qquad p_2(i,j)=|C_{ij}|^2/Z_{2m}
\]
are normalized by positivity and the trace identities. In law q the normalized trace in (1) is the Laplace transform of the sum of the \(qn\) nonnegative link energies Y, counting each marked slice separately. The two rows in the second law can be dependent.

Take marks on the time-zero cut or the two cuts at times 0 and m. For now assume all marks have mutual space-time distance more than \(20J\) in the periodic maximum metric, where \(J=\lfloor(\beta/16)^{1/3}\rfloor\). We need the following bound for disjoint sets A and B of these marks, empty products allowed,
\[
  \left|E_{p_q}\prod_{i\in A}(Y_i-a)\prod_{j\in B}Y_j^2\right|
             \le(C_2\beta^{-1/3})^{|A|} C_2^{|B|}.              \tag{2}
\]
A mark here specifies a link and a cut.

Leave the temporal links unintegrated. Let \(w_-,w_+\) be the two adjacent weights at a marked link, each with half the spatial action. Define
\[
 G_\pm=\beta^{-1/2}\nabla_e\log w_\pm,\quad
 f=G_-\cdot G_+,\quad
 g=\frac{\Delta_e w_-}{\beta w_-}\frac{\Delta_e w_+}{\beta w_+}.    \tag{3}
\]
In the original Wilson expectation at period \(qm\), replace each \(Y_i-a\) by \(f_i-a\) and \(Y_j^2\) by \(g_j\). This is exact. Integrating a pair of harmonics with one gradient on each multiplies the diagonal pairing by \(\ell(\ell+2)\). Using the Laplacian on each gives its square. Differentiate the open kernels before identification. No face touches both open ends or two marks, so the products use just (3). Smooth kernels on the finite product allow these finite-order identities by spectral expansion, also for odd m.

Each \(G_\pm\) is a signed sum of scaled imaginary plaquettes, based at the tail of the link, with the same overall sign on both sides. The spatial coefficients are halves and the one electric coefficient on each side has magnitude one. Orient faces by their incidence on the link. The absolute value of g is bounded by a fixed polynomial of degree four in the six scaled face chords, using \(\Delta_{S^3}u=-3u\) in quaternion coordinates.

### 2. Conditional moments in disjoint boxes

In the periodic law leave free the internal links of a box of radius \(4J\) at each mark and condition on the remaining field \(\mathcal H\). No plaquette meets two free boxes. All paths and derivatives below are strictly internal. Write \(E_i\) for integration in box i given the exterior, and \(\|\cdot\|_{p|i}\) for its conditional norm.

For each nonempty straight width-one strip in a box of length l let
\(U=\sqrt{\beta/l}\,|U_{\partial{\rm strip}}-1|\), including single plaquettes. In box i let M denote **any deterministic convex combination** of 1 and \(E_i e^{cU^2}\). Values of M may differ between estimates. For sufficiently small absolute c, any choice of one such \(M_i\) per box satisfies
\[
                       E\prod_i M_i\le C_3^{\#\text{boxes}}.       \tag{4}
\]
Indeed expand the averages, then undo the conditioning by conditional independence. Group strips by their long axis and use Hölder over the four groups. In a common axial frame along a given axis the strip chord equals the norm of the sum of successive differences of a transverse link, allowing inversion. Split a strip crossing the common closure into two pieces by the triangle inequality with the original normalization. Each piece uses the same frame up to isometric endpoint transformations. Use Hölder also over the two pieces after bounding the squared chord by twice the sum of their squares. For one piece per box the normalized rows have disjoint crossing supports, operator norm at most one and squared Hilbert–Schmidt norm at most four times the number of boxes. At most two transverse sites per quaternion row are marked. SEED60 (8), with the common closing rotation when needed, gives (4). The transfer proof works for all periods here. No strip estimate under arbitrary pins is assumed.

For \(p\ge2\) one has \(\|U\|_{p|i}\le C\sqrt p\, M^{1/p}\).
For deterministic weighted sums of estimates \(c_j M_j^\theta\) with \(c_j\ge0,\ 0<\theta\le1\), the bound is \((\sum c_j)M^\theta\) by concavity. In a product use weighted arithmetic-geometric mean to add exponents and change M. Also \(M\ge1\). Thus a complicated finite deterministic list of strips can cost just one M at the end of a box calculation. A maximum over the realized field would not have this property.

### 3. A quadratic comparison with simultaneous errors

Use the four-dimensional full-space curl d on edges and the orthogonal curl projection \(\Pi\) on faces. Work in a common signed coordinate frame in each box. Set \(\delta=\beta^{-1/2}\). Use \(F(h)\) for a fixed finite combination of scaled imaginary face components of one color as in SEED69 §1. The h here have bounded coefficients and fixed support near the root. We claim
\[
       \left|E_i F(h)^2-\|\Pi h\|_2^2\right|
                        \le C_h J^{-1} M .                        \tag{5}
\]
Rebase the incident faces to the actual link tail when evaluating (3). Negative plaquettes require at most a bounded change of base, whose frame error costs \(C\delta M^{2/p}\) at fixed order \(p\ge2\) by a bounded number of local swaps and conditional Hölder. Use p equal to 16 when multiplying by another face. Its effect in (5) is absorbed.

We detail the conditional adaptation of SEED69 (5)–(15). For each face use the truncated point potential \(v=\chi_r d^* A_4^{-1}\delta_f\) there, \(A_4\) the scalar positive lattice Laplacian, \(r=\lfloor2^{-20}J\rfloor\). Combine linearly for h. Put \(\partial_v=\delta D_v\) in the selected parallel color and \(Z_v=\delta^{-1}D_v S\), where S is the unscaled full face price. These generators are Haar divergence free by the signed path property in SEED69 (5). All integrations by parts hold conditionally. We use
\[
              \|F(h)-Z_v\|_{16|i}\le C_h J^{-1/2} M^{2/16}.     \tag{6}
\]

Here are the details of the iteration.

* Use \(p_l=16\cdot2^l,\ r_l=\lfloor2^{-20-l}J\rfloor\) until the last radius above the fixed threshold in SEED69. For an admitted face at level l put \(p=p_l,\ r'=r_l\). A framed chord is at most the sum of a bounded number of width-one strip chords of length \(O(J)\), by moving the added step across the later coordinate runs. It costs \(C\delta\sqrt{pJ} M^{1/p}\) in conditional norm. Scaled faces cost \(C\sqrt p M^{1/p}\). The score bound \(C\sqrt p\|v\|_{\ell^2}\) holds even conditionally by the deterministic parallel Hessian and odd-power integration.
* In SEED69 (7)–(10) the first term costs \(C(\sqrt{pJ}/r'+\delta p J)M^{2/p}\) by additive curl, summation by parts and (6) of that note. The cube errors in the local cube tree cost \(C\delta p r'M^{2/p}\). The remaining rotations multiply scaled faces, with deterministic coefficients \(b_j\) of absolute mass at most \(Cr'\) and the inverse-cube majorants of that note.
* Replace each such face by its next score and next residual. For the score sum \(W_0=\sum b_jY_j Z_j\) use SEED69 (12)–(14) **before** bounding any random rotation. Here \(Y_j\) is the rotation difference of that proof. At order \(p/2\) the costs of \(Y_jZ_k\) and \(Y_jY_k\) are respectively \(C\delta p\sqrt J M^{1/p}\) and \(C\delta^2pJ M^{2/p}\). With \(u=\|W_0\|_{p|i}\) the same single integration gives
\[
 u^p\le C\delta J u^{p-1}
          +C p^2\delta^2(J^{3/2}+J^2)M^{2/p}u^{p-2}.
\]
Thus \(u\le Cp\delta J M^{1/p}\).
* If the next residual costs \(u_{l+1}M^{2/(2p)}\) at order \(2p\), its product with a rotation costs \(C\delta\sqrt{pJ}\,u_{l+1} M^{3/(2p)}\) at order p. All the sums have deterministic majorants. Taking the common exponent \(2/p\) gives a deterministic coefficient recursion
\[
 u_l\le C\left(\sqrt{p_lJ}/r_l+\delta p_l J\right)
               +C r_l\delta\sqrt{p_lJ}\,u_{l+1}.
\]
The last level costs \(C\sqrt{p_l}\). Since \(16 J^3\le\beta\), the additive terms are \(O(2^{3l/2}/\sqrt J)\) and the multipliers \(O(2^{-l/2})\). The iteration sums by the convergent series in SEED69 §4. This proves (6). The choice of the convex average M at each stage uses only deterministic weights in that stage and its descendants.

For the quadratic comparison use the exact identity
\[
 E_i F(h)^2=E_i\big[(F(h)-Z_v)^2+2\partial_v F(h)-\partial_v Z_v\big].
\]
It gains the square of the error in (6). At identity the last two terms are \(2\langle h,dv\rangle-\|dv\|_2^2\). The first differentiated term uses only bounded offsets near the root and bounded point coefficients. The parallel color kills the path commutator in that component. Its mean error is at most \(C_h\delta M\). In the second, the site rotations cancel in the real action. Two parallel insertions have no linear imaginary error at identity, so the error is bounded by
\[
 C\sum_g\left(\sum_{e\in g}|v(e)|\right)^2
                         \sum_{e\in g}|L_e-1|^2
\]
with \(L_e\) the framed link. Its conditional mean is \(O_h(\delta^2 JM)\) using the inverse cube and the strip bounds. This is also the parallel Hessian calculation of SEED71qg (6). Finally
\[
 2\langle h,dv\rangle-\|dv\|_2^2
       =\|\Pi h\|_2^2-\|\Pi h-dv\|_2^2 .
\]
The squared tail is \(O_h(J^{-4})\) by the inverse-fourth difference bound, including the cutoff derivative. This proves (5).

Let \(h_\pm\) be the two six-face incidence lists of (3) with four half coefficients and one respective temporal incidence. The sum is \(d{\bf1}_e\) up to a common sign. Polarizing (5) yields
\[
     |E_i f-a|\le C J^{-1}M,\qquad
     a=3\langle\Pi h_-,\Pi h_+\rangle
      =\tfrac34(6-\|\Pi(h_+-h_-)\|_2^2)\in[3,9/2].
\]
The constant is the same in both thermal laws. The polynomial bound for g gives \(E_i|g|\le CM\). Conditional independence and (4) now prove (2).

Taking absolute values of the centered factors in the original integral would fail. Condition on all but the separated marked links. They are independent spherical tilts with fields \(\beta b\), where \(b=b_++b_-\) sums the two endpoint staple vectors and \(|b|\le6\). At angle \(\theta\) to b,
\(f\le\beta|b|^2\sin^2\theta/4\)
by the squared projected sum. The cap \(\theta\le(1+\beta|b|)^{-1/2}\) has probability bounded below by an absolute constant by its Haar volume and the spherical normalizer. Take any axis if b vanishes. On the cap \(f\le3/2\). Hence \(E\prod|f_i-a|\ge c^{|A|}\).

### 4. A bound on the entire signed variation

Color the \(qn\) marks by \(\chi\le C J^3\) colors so each color has the required spacing. Indeed the graph degree is \(O(J^3)\) on either cut, and the two cuts are m apart. Use Hölder over the colors in the **spectral probability law**. For a single color I, set \(s=\chi t\). The positive polynomial majorant
\(e^{-sY}\le 1-sY+s^2Y^2/2\)
and (2), after expanding around \(1-sa\), give
\[
 E_{p_q}\exp(-s\sum_{i\in I}Y_i)
 \le [|1-sa|+Cs/J+Cs^2]^{|I|}
 \le \exp\{|I|(-as+Cs/J+Cs^2)\}.
\]
The last step uses \(|1-y|\le1-y+2y^2\) for \(y\ge0\). Jensen and the one-mark bound give the lower line. Thus the convex function
\(b_q(t)=(qn)^{-1}\log(\operatorname{Tr}B_t^q/Z_{qm})\)
satisfies
\[
 -(a+C/J)t\le b_q(t)\le -(a-C/J)t+C\chi t^2 .
\]
Both have initial value zero. Adding \((a+C/J)t\) to each makes it nondecreasing by convexity. The sum of their increases bounds the variation of their difference. Since \(K_H(t)-K_m=2n(b_1-b_2)\), this proves (1).

### 5. The original Poisson generator and the common integral

Write \(K_P(t)\) for SEED71qvzg (1), \(x=\sqrt\beta\,t\) and \(\mathcal R_P(x)=-tK_P'(t)\). Use the monotone coordinate wrap trees there. For this same operator the lower limit \(m^{-11}\) in (23) of that note may be replaced by \(m^{-8}\) at the same price.

Indeed let \(n_{je}\) count occurrences of pivot or free variable j in reconstructed edge e, counting inversions too. An ordinary chord in direction i has an inverse word of length at most \(2L\), \(L=2m\), with no repeated pivot. The pivot step moves the base one unit back along a later axis and preserves the i coordinate. A wrapping chord uses a transverse monotone path of at most \(2L\) steps with two reconstructed ordinary edges per step, one on each wall. Its word length is \(O(L^2)\). An ordinary pivot can occur at most twice there. On each wall the transverse path crosses the given ordinary direction and longitudinal layer at most once. The wrapping pivots and free root occur at most once. There are \(3L^2\) wrapping chords. Consequently
\[
           \sum_{j,e} n_{je}^2\le C N L.
\]
The Hessian of one incident face in the unscaled j variation costs at most \(\beta(\sum_{e\in f}n_{je})^2\) by differentiating the word twice. Bounded incidence in SEED71qvzg (20) gives a total second degree moment, summed over j, of at most \(C\beta NL\) at periods m and \(2m\). Cauchy with \(\sum_{j=1}^{2N+1}j^2=O(N^3)\) bounds either initial mean there by \(C\sqrt\beta N^2\sqrt L\). Both means decrease, giving
\[
 \int_0^{x_0/\sqrt\beta}|K_P'(t)|\,dt\le C x_0 m^{13/2}.          \tag{7}
\]
This uses a count and does not rely on contrast cancellation.

Taking the outer endpoint bound of SEED71qvzg-codex-shelling at 779d84d7e as input, put \(t_0=\beta^{1/4}/n\). We obtain the two representations
\[
 \begin{split}
 K_m &=
   \int_{m^{-8}}^{\beta^{-3/40}}\mathcal R_P(x)\frac{dx}{x}
               +O(m^{-3/2}+\beta^{-1/500})\\
     &=\int_{t_0}^{\infty}[-K_H'(t)]\,dt+O(\beta^{-1/12}).       \tag{8}
 \end{split}
\]
The second line is independent of the outer input. On each finite lattice the heat semigroup tends to the constants, with exponential convergence after any positive time by the compact-sphere spectrum. The two costs share both endpoints. There is no step matching their derivatives at intermediate times. On either path it suffices to bound the positive part of the remaining inward response, restricted to the band \(0.0305\le K\le0.061\), with strict limiting upper margin below 0.0305. This follows by clipping to the band before integrating and using the small endpoint errors.

## Not done / not checked

**GAP.** Neither integral in (8) has been bounded on the full remaining range. In particular (1) does not give a bound of 0.061 for \(K_m\). All comparisons use smoothing time at fixed bare coupling. The trace premise at matched physical scale and the continuum mass gap remain open.

## Resume here

For the heat formulation, the two spectral Laplace laws let one subtract a common linear term at no price. Continuing (1) to a positive fraction of the full response would require matching their *tilted* intensive slopes far beyond the neighborhood where the unperturbed quadratic estimate (2) suffices. Tests that estimate each free energy to a fixed relative error in its logarithm can already miss the cancellation in (1).
