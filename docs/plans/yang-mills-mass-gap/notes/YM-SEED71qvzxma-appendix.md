# YM-SEED71qvzxma appendix. Typical high means, lines and local tests at an earlier width

## Result and assumptions

Use the sharp, disjoint split of SEED71qvzxma (1)–(3) for periodic four-dimensional fundamental SU(2) Wilson theory. The chart periods satisfy \(b\le N_i\le2b\), with \(b\asymp t^\alpha\), \(1/2<\alpha<1\), \(\alpha-1/2<\gamma<\alpha/2\), \(r=t^{-\gamma}\). Write
\[
   L=\log t,\qquad \lambda=t^{-1/2},\qquad \tau=\lambda\sqrt L,\qquad
   d=b^{-1},\qquad \theta=d/\lambda,\qquad \iota=\lambda+d/r.
\]
Write \(v=\lambda(z+y)\) for the unscaled transverse field in \(e^v e^a\), D for the positive scalar Laplacian, \(\Pi\) for projection to the mean-zero co-closed slice and \(P_L,P_H\) for its low and high projections. Use counting norms. The notation \(O_L\) or \(\lesssim_L\) allows a fixed power of L.

**Conjectured**, for review. Sections 1–3 assume SEED71qvzxma §§1–7, in particular (4), (8)–(11) and the marginal Hessian. At each fixed allowed angle a, use the normalized chart law before any sign selection or reweighting. A typical low field has
\[
                      \lambda\|E[y\mid z]\|_\infty\lesssim_L\lambda^2 .
\]
For any polynomial list of deterministic real tests q at that angle, outside probability \(t^{-P}\) for any fixed P, simultaneously
\[
  |\langle q,v\rangle|
      \le C_P\tau\,\|D^{-1/2}\Pi q\|+
                          C_P\lambda^2 L^{C_0}\|q\|_1 .            \tag{A1}
\]
Constants may depend on the list size exponent but are uniform over a. Tests may depend deterministically on a. Choosing them using the rest of the field would need a separate argument. Sections 4–5 give a transfer to another ordinary stationary torus under earlier coverage and pressure bounds. The cost of curvature in the angular background is explicit.

## Evidence

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
git ls-tree -r --name-only b726fff3c "$N" | grep -E '/YM-(R(373|374|379|380|397|398)-|SEED71qvzx(i|ma|ml)-)'
~~~

**Source-claims** include the stationary reflection and repeated slab arguments of R374, the high and low chart estimates in SEED71qvzxma and the nonlinear angular estimate in SEED71qvzxml. Section 4 assumes an already obtained pressure estimate at the reference periods.

### 1. Mean at a given low field

Write \(m=m(z)=E[y\mid z]\) and \(w=z+m\). The uniform estimate (11) of the main paper already gives \(\|m\|_\infty=o(\theta)\) on the entire low domain. Revisit its proof and retain the linear term before the high projection. By translation invariance of the constant-field Hessian,
\[
                 G(S_a''(0)-S_2)z=0 ,
\]
where \(G=D^{-1}P_H\), \(S_2=S_0''(0)\) and the operators in parentheses can be taken in the ambient extension. They preserve each input frequency, even if they change its polarization. Thus the first term \(d\zeta\) of (11) can be replaced by \(d\|m\|_\infty\). Put \(Z=\|z\|_\infty,\ M=\|m\|_\infty\). We obtain
\[
 M\lesssim_L r^{-2}
   \big[d M+\lambda(Z^2+M^2+d)+\lambda^2(Z+M+\iota)+\lambda^3\big].
\]
Since \(\lambda M^2\le C d M,\ \lambda^2/d\to0,\ d/r^2\to0\) with power margins in the last two relations, all terms involving M are absorbed. Use \(2\lambda Z\le Z^2+\lambda^2\) and \(\lambda\iota\le C d\). This proves, throughout the domain,
\[
                   M\lesssim_L \lambda r^{-2}(Z^2+d).             \tag{A2}
\]

Under the fixed-a joint law both cutoffs, the volume density and action are translation invariant. For the determinant this uses the mean-zero gauge formula R373 (4), whose ratio to the pinned formula is constant. The low mean is zero since all zero frequencies are absent. The actual low marginal is strongly log-concave in the metric D by SEED71qvzxma §7. By the convex-domain log-Sobolev estimate of R397 §3 in that metric and the exponential tilt argument,
\[
 E\exp(\langle q,z\rangle)\le\exp(C\|D^{-1/2}P_Lq\|^2).
\]
The inverse diagonal costs \(O(r^2)\) on the low space by the four-dimensional shell sum. Thus \(Z\le C_P r\sqrt L\) with failure at most \(t^{-P}\) after a union over all components. In (A2) this gives \(M\lesssim_L\lambda\), with any desired fixed polynomial failure. For \(p\ge1\), \(\|Z\|_{2p}\le C r\sqrt{p+L}\) and \(\|M\|_p\lesssim_L\lambda(p+L)\).

### 2. Paying the dependence on z

For \(u=y-m(z)\), the high conditional gives
\[
 E[\exp(\langle q,u\rangle)\mid z]\le\exp(C\|D^{-1/2}P_H q\|^2)
\]
uniformly in z. Multiply by \(\exp(\langle q,z\rangle)\), integrate against the actual low marginal and use the orthogonal splitting. This proves a sub-Gaussian bound with variance proxy \(C\|D^{-1/2}\Pi q\|^2\) for \(\langle q,z+u\rangle\). Applying it to both signs of scalar multiples and using (A2) on one common good low event proves (A1). For \(p\ge1\) the same calculation gives
\[
    \|\langle q,v\rangle\|_p\le C\lambda\sqrt p\,\|D^{-1/2}\Pi q\|
                    +C\lambda^2 L^{C_0}(p+L)\|q\|_1 .
\]
No independence among the high means at different links is used.

### 3. Lines and kernels

Consider one oriented straight line with n consecutive distinct underlying links, \(1\le n\le N_i\). An array q supported there with bounded entries has \(\|D^{-1/2}\Pi q\|^2\le Cn\). Indeed, dropping the transverse projection but omitting the scalar constant, the multiplier on the line at longitudinal frequency k is
\[
       \frac1{\prod_{j\ne i}N_j}\sum_{\substack{p\ {\rm transverse}\\(k,p)\ne0}}
                         \frac1{\rho_k^2+\rho_p^2}\le C .
\]
Use the summable inverse square in the three transverse directions and \(O(1/b)\) for the possible \(p=0\) term as in R374 §5. This holds for a shorter segment by zero extension and for deterministic rotations of individual entries. By (A1), sums of such rotated v entries are bounded by \(C_P\tau\sqrt n\) simultaneously on all intervals, including cyclic ones, since \(L^{C_0}\lambda\sqrt b=o(1)\).

For the positive run write \(A_i=e^{a_i}\) and \(q_j=\operatorname{Ad}(A_i^j)v_{x+ji,i}\), indexing from zero. The path product times \(A_i^{-n}\) on the right is \(\prod_{j<n}e^{q_j}\). For an interval let \(E_I=\prod_{j\in I}e^{q_j}-1\). We have \(E_{I_1I_2}=E_{I_1}+E_{I_2}+E_{I_1}E_{I_2}\). On the simultaneous sum event write \(|\sum_I q_j|\le K\tau\sqrt{|I|}\). By induction \(|E_I|\le2K\tau\sqrt{|I|}\). Indeed split in halves recursively. Assuming the bound on all proper subintervals, at each depth the sum of the norms of the product errors is at most \(C K^2\tau^2 |I|\). The singleton Taylor errors have the same total bound. Hence
\[
       \left|E_I-\sum_{j\in I} q_j\right|
          \le C K^2\tau^2 |I|\log(2|I|)=o(K\tau\sqrt{|I|})
\]
uniformly since \(K\tau\sqrt b L=o(1)\). The singleton bound follows from the exponential chord inequality. Thus on every run
\[
         \left|\prod_{j<n}(e^{v_{x+ji,i}}A_i)- A_i^n\right|
                      \le C_P\tau\sqrt n.                           \tag{A3}
\]
Inversion handles reversed runs. This uses the ordered-product identity in SEED71qvzxi §2 in the opposite direction and avoids the long-line bias term of R374 §5.

For a kernel row \(q_s\) on the comparison torus suppose \(\|q_s\|_1\le C,\ \|q_s\|_2\le Cs^2\) for \(0<s\le C\). Below frequency s use the Fourier coefficient bound \(C/\sqrt W\) and the inverse-square sum. Above s use the second norm and \(\rho^{-2}\le s^{-2}\). Thus \(\|D^{-1/2}\Pi q_s\|\le C s\), also when s is below the first nonzero frequency. In particular (A1) yields
\[
                 |\langle q_s,v\rangle|
                    \le C_P(\tau s+\lambda^2 L^{C_0}).             \tag{A4}
\]
The norms suffice after arbitrary restriction, reflection, deterministic rotations and multiplication by bounded scalar tapers. They hold for R380 (7) and smooth scalar cutoffs on a larger torus restricted to any lifted cube embedding in the comparison torus. Bounded multiplicity of reindexing suffices. For a sum of geometrically spaced rows through upper scale R with \(O(L)\) terms the charge is \(C_P(\tau R+\lambda^2 L^{C_0+1})\). It is \(O_P(\tau R)\) when \(R/\lambda\) grows by a power, with \(O_P\) denoting the prescribed polynomial success. At a single \(s\ll\lambda\) the second term in (A4) may exceed the first.

### 4. Transfer of a local event with a polynomial loss

Put \(B\asymp t^\alpha\) integer and take the reference torus \(D_0=(2B)^4\), meaning four periods \(2B\). Denote unnormalized periodic Wilson integrals by \(I_N[f]\), \(g(N)=\log I_N[1]\) and normalized laws by \(\mu_N\). Suppose
\[
 \begin{split}
   g(N)&\ge p_\infty(t)|N| \qquad(N_i\ge4B),\\
   g(M)&\le p_\infty(t)|M|+C_p L \qquad(2B\le M_i\le4B).
 \end{split}                                                       \tag{A5}
\]
Here \(|N|\) is the product of the periods. The lower estimate is ordinary positive-transfer monotonicity. The upper follows, for example, from the conclusion of R398 (3) at B, with its constant enlarged by \(4^4\). At larger B than covered in that paper the corresponding pressure bound must already have been obtained, for instance by the same recurrence using the information estimate at that B.

Let \(\mathcal F\) be a gauge-invariant bad event on a lifted closed B-cube, with tangential boundary links included. Dependence on the target shape is allowed. Suppose every placement by translation and coordinate reflections on \(D_0\) has
\[
                       \mu_{D_0}(\mathcal F)\le C_A t^{-16A}.
\]
Then uniformly over \(N_i\ge4B\),
\[
                        \mu_N(\mathcal F)\le C'_A t^{C_*-A},
              \qquad C_*=16 C_p .                                 \tag{A6}
\]
In particular the power loss is fixed before choosing A. The input uses the actual unweighted law. Coverage on \(D_0\) by the sixteen wrapping-sign charts with failure \(O_A(t^{-16A})\), together with a uniform bound of the same order on each normalized chart, suffices. Indeed the sign on any lifted cube is a site gauge, and each chart's unnormalized probability mass is at most one. No lower bound on the mass of a selected sign or angular subdomain is required.

To check (A6), use \(f=1+t^A{\bf1}_{\mathcal F}\). On \(D_0\) the integral of the product of sixteen alternately reflected f's is at most \(C'_A I_{D_0}[1]\) by Hölder, since \(\mathbb E_{\mu_{D_0}}f^{16}\le 2^{15}(1+C_A)\) at each placement. This permits shared boundary links. The rest uses only R374 §§1–2. More explicitly, choose \(n_i\) the largest dyadic integer at most \(N_i/(2B)\), and \(n_*=\prod_i n_i\). Adjacent duplication by (7) of R374 gives
\[
   (\mathbb E_{\mu_N} f)^{n_*}\le I_N[w]/I_N[1],
\]
where w carries \(n_*\) copies on the occupied rectangle. The leftover length in each direction is partitioned into an even number of pieces of lengths in \([B,2B]\) as there. Write \(m_i\) for all interval counts and \(m_*=\prod_i m_i\), so \(m_*\le4^4 n_*\). Schatten Hölder in the four axes, as in R374 (9)–(11), gives
\[
 \log I_N[w]\le\frac1{m_*}\sum_J \log I_{N(J)}[w_J^{\rm rep}],
                   \qquad\frac1{m_*}\sum_J |N(J)|=|N|.
\]
Here J ranges over the \(m_*\) tiles, \(N(J)_i=m_i h_i\) for its lengths \(h_i\), and the single tile weight (one on unoccupied tiles) is repeated under alternating reflections.

In any one axis this repeated integral is \(\operatorname{Tr}[(K K^*)^{m_i/2}]\), where K is the kernel for the first slab, including all copies transverse to it. It is bounded by \((\operatorname{Tr} K K^*)^{m_i/2}\) by positivity of \(K K^*\). The shorter integral has two slabs in this axis and retains the alternating pattern in the other axes. Repeat in all four axes. The result is bounded by the corresponding integral on periods \(2h_i\), raised to \(m_*/16\). For occupied tiles this is the sixteen-copy estimate on \(D_0\), and for unoccupied tiles it is the unweighted integral. Thus in all cases
\[
 \log I_{N(J)}[w_J^{\rm rep}]
    \le p_\infty |N(J)|+\frac{m_*}{16}\big(C_pL+\log C'_A\big),
\]
with \(C'_A\ge1\). Subtract \(g(N)\) and divide by \(n_*\) to obtain \(\log\mathbb E_{\mu_N} f\le16(C_pL+\log C'_A)\), which proves (A6) upon adjusting the prefactor. The sharper short-box operator-norm estimate of R374 §3 is unnecessary here. The comparison uses the same t and only ordinary stationary Wilson probabilities.

### 5. Local frames and the angular price

Suppose the chart and coverage inputs of §4 hold with the required powers and \(b=B\). Within a lifted B-cube take a smaller closed cube of side \(m_0\le B\). Use local coordinates \(0\le y_i\le m_0\) and write
\[
                   E_A=B^2\max_{i,j}|A_i A_j-A_j A_i| .
\]
The chart cap gives \(E_A\le C\) deterministically. One may instead insert a sharper deterministic upper bound for \(E_A\) on the reference chart, charging the complementary probability before (A6). Orientation changes send \(A_i\) to \(A_i^{-1}\) and the corresponding logarithm v to \(-\operatorname{Ad}(A_i^{-1})v\), with the link relocated. The commutator norm is preserved, and wrapping signs on the lifted cube are removed by a site gauge.

Take \(Q_y=\prod_{i=1}^4 A_i^{y_i}\) in fixed order in this chart frame. Commuting a single \(A_i\) through the later factors costs at most \(4m_0 E_A/B^2\) in chord, hence
\[
    |Q_yA_i Q_{y+i}^{-1}-1|\le4m_0 E_A/B^2,\qquad
    \log(Q_y e^{v_{y,i}}A_iQ_{y+i}^{-1})
         =\operatorname{Ad}(Q_y)v_{y,i}+O(m_0 E_A/B^2).
\]
The logarithm uses its fixed Lipschitz neighborhood at the identity for large t. The coefficient rotations are deterministic at fixed a. Consequently in this one local frame, for all straight runs of length \(n\le m_0\), and any polynomial list of tapered geometric sums as in §3 with scale at most R, the following bounds hold simultaneously with any required polynomial success on \(D_0\):
\[
 \begin{array}{ll}
 \text{path chord to identity} &
       C_P\tau\sqrt n+C n m_0 E_A/B^2,\\
 \text{absolute kernel sum on the link logarithms} &
       C_P(\tau R+\lambda^2L^{C_0+1})+C L m_0 E_A/B^2 .
 \end{array}                                                        \tag{A7}
\]
The first row follows from (A3) and telescoping only the deterministic angular paths. For a rectangle of sides at most n, (A3) alone gives the smaller angular charge \(C n^2 E_A/B^2\) by commuting the two powers. In the second row absolute value is taken after summation and the \(\ell^1\) bound on each dyadic row pays the logarithm error. A single specified signed line sum with bounded coefficients and line lengths n has the same bound as the first row by (A1).

To transfer, fix the deterministic thresholds, replacing \(E_A\) by its admitted upper bound. Use failure of existence of a frame meeting the closed inequalities, including a small closed logarithm neighborhood. Existence is measurable by compactness of the finite site gauge group and continuity on this neighborhood. This event is gauge invariant and depends only on the closed B-cube. Its placements are covered by the same proof. Apply (A6), choosing A large enough to pay the requested power and any additional polynomial list of cubes on the target torus. This does not select a compatible global system of frames across the cubes.

For example, set \(m_0\asymp t^\nu,\ R=t^{-\Gamma}\) with
\[
                         0<2\Gamma<\nu<(4\alpha-1)/3 .
\]
Then \(m_0\ll B,\ m_0R^2\to\infty,\ m_0^{3/2}/B^2\ll_{\rm pow}\lambda\) and \(\lambda\ll_{\rm pow}R\). Hence bounded \(E_A\) suffices in (A7) for the two costs \(C_P\tau\sqrt n\) and \(C_P\tau R\). The inequalities admit \(\alpha_{\rm next}-1/2<\Gamma<\alpha_{\rm next}/2\) whenever \(\alpha<\alpha_{\rm next}<(2\alpha+1)/3\). This is a local compatibility of scales. Subdividing an entire square of side \(n\gg B\) and summing angular costs by triangle inequality still permits a cost of order \(n^2/B^2\). Neither a long-rectangle estimate at the next width nor chart coverage there follows from (A7) alone.

### 6. Retuning the split and using the angular marginal

Suppose coverage at B holds for one admissible sharp cutoff \(r=t^{-\gamma}\), with the angular margins needed for the new chart. Use the same angular and site coordinates and take any new \(\gamma'\) with \(\gamma\le\gamma'<\alpha/2\), writing \(r'=t^{-\gamma'}\). The new low component \(z'\) is a spectral restriction of z. Linear tails under the original low marginal as in §1 give
\[
       \|\lambda z'\|_\infty\le C_P\tau r',\qquad
       \|v\|_\infty\le C_P\tau,\qquad
       \|\lambda y'\|_\infty=\|v-\lambda z'\|_\infty\le C'_P\tau .
\]
The second bound is (A1) with single entries. The first uses the inverse diagonal of the restricted range without an operator norm on the entrywise maximum space. These transverse bounds are interior to the new cutoffs at any fixed positive thresholds since \(B\tau r'\ll_{\rm pow}1,\ \tau\ll_{\rm pow}r'\). Failure inside the old image costs \(O_P(t^{-P})\) in absolute mass by the same unselected comparison as in §4. Thus coverage transfers to the smaller cutoff with that added failure. The original angular margin must fit the new cap and cone, which holds for example with a fixed strict cap margin and \(B\,{\rm dist}(a,\mathcal C)=o(1)\). One does not need sharper coverage at the next, larger width to make this change on the reference torus.

Assume now the additional conclusion SEED71qvzxml (3) at that new cutoff. On \(D_0\) this gives
\[
                \max_{ij}|A_i A_j-A_j A_i|
                      \lesssim_L \lambda r'/B                    \tag{A8}
\]
with arbitrarily prescribed polynomial failure inside each chart. Use (A7) at \(m_0=B\) with \(E_A\lesssim_L \lambda B r'\), transferring by (A6). For any \(R=t^{-\Gamma}\gg_{\rm pow} r'\) the path cost then fits \(C_P\tau(\sqrt n+nR/L)\) and each aggregate kernel cost fits \(C_P\tau R\). In particular the path cost is \(C_P\tau\sqrt n\) through \(n\le R^{-2}\). The single-link cost is \(C_P\tau\) and \(BR^2\) grows by a power.

For coordinate rectangles whose larger side n is at most B the same comparison gives
\[
          |1-U_{\partial\mathcal R}|
                \le C_P\tau\sqrt n+C_P L^{C_1}\lambda n^2 r'/B .
\]
For \(n>B\), subdivide the two edge lengths into at most \(\lceil n/B\rceil\) pieces each. In a lifted rectangle successive gluings along shared sides add chord bounds by translation of basepoint, conjugation and the triangle inequality on SU(2). The same argument applies when the rectangle projects onto a wrapping path, since its lift has the shared edges with opposite orientations. No independence or compatible local frames are needed. Thus the total charge is at most
\[
          C_P\tau n^2 B^{-3/2}+ C_P L^{C_1}\lambda n^2 r'/B.
\]
For all \(1\le n\le C t^{\alpha_{\rm next}}\), choose the strict powers
\[
 \alpha<\alpha_{\rm next}<\frac{3\alpha+1}4,\qquad
 \alpha_{\rm next}-\frac12<\Gamma<\alpha+\gamma'-\alpha_{\rm next},
         \qquad \gamma'<\alpha/2 .                               \tag{A9}
\]
They exist by taking \(\gamma'\) sufficiently close to \(\alpha/2\). In particular \(\Gamma<\gamma'<\alpha/2\). Both terms for \(n>B\) are \(o(\tau nR/L)\), with strict power savings covering every fixed log factor. The same bound holds for the angular term at \(n\le B\). Combining the two regimes yields
\[
          \boxed{\ |1-U_{\partial\mathcal R}|
                    \le C_P\tau(\sqrt n+nR/L)\ }.                 \tag{A10}
\]
It holds with polynomial success for a polynomial list of such rectangles on target periods at least \(4B\). The powers in the reference coverage must pay the loss in (A6) and every union, as before. This route to long rectangles uses the angular marginal and differs from propagating a detoured path over many crossings.

In particular (A9) can be repeated at the level of these exponents if coverage with the angular margin and (A5) are obtained at each new width. A finite number of strict steps can reach any predetermined exponent below one. The local and rectangle conclusions alone provide neither the moving gauge argument for coverage nor the information and pressure estimates at the next width.

### 7. Perimeter version for a full reference cube

By SEED71qvzxml (11) one can replace (A8) by \(o(\lambda B^{-3/2})\) outside every fixed polynomial failure. This estimate holds inside the original reference chart at any admissible sharp cutoff. Then on a B-cube with \(m_0=B\), every path in (A7) costs \(O_P(\tau\sqrt n)\) through \(n=B\). Every scalar row testing the tapered logarithms in (A4), at every scale \(s\le C\) including below \(1/B\), costs at most
\[
        O_P\!\left(\tau s+\lambda^2L^{C_0}
                                +\lambda/\sqrt B\right).
\]
For \(R\sqrt B\) growing by a power, this is bounded by \(C_P\tau(s+R)\). This applies simultaneously to any polynomial list of band kernels on the target, any output positions, and bounded tapers included in the deterministic test list. It only requires the band row bounds and restriction to the reference cube as in §3. The same local frame can be used in the line and band estimates.

Apply (A6) to the simultaneous test, allowing the finite list to depend on the chosen cube location. The norm estimates are uniform under every reflected placement. For target periods \(O(t^C)\) a polynomial union covers all locations. Rectangles with \(n\le B\) have the bound \(C_P\tau\sqrt n\). For \(n>B\) sum the subrectangle bounds as in §6, obtaining \(C_P\tau n^2/B^{3/2}\). In this version (A10) follows as soon as
\[
        \alpha_{\rm next}+\Gamma<3\alpha/2,\qquad
        2\Gamma<\alpha,\qquad R=t^{-\Gamma}.
\]
No equality of gauges on different comparison cubes is assumed.

## Checks and limits

**GAP.** The stationary transfer uses an earlier pressure bound with cost \(O(L)\) **per reference torus**. A failure estimate on a chosen chart alone cannot replace the actual reference-law probability in (A6). The absolute thermal count still requires a separate estimate.
