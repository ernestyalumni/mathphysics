# A tree-exact determinant bound for the normalized O(4) spin partition

## Result

Let \(G=(V,E)\) be a finite undirected loopless multigraph. Assign each bond \(e\) a coupling \(\beta_e\ge0\) and each vertex an independent uniform unit vector \(u_v\in S^3\). Put
\[
 Z_*=\frac{\mathbb E\exp\{\sum_{e=vw}\beta_e u_v\cdot u_w\}}
              {\prod_e c(\beta_e)},\qquad
 c(\beta)=2I_1(\beta)/\beta,\qquad r(\beta)=I_2(\beta)/I_1(\beta),
\]
where \(c(0)=1,\ r(0)=0\). For the two orientations of each bond define
\[
 B_t(a,b)={\bf1}_{\operatorname{head}(a)=\operatorname{tail}(b),\ b\ne\bar a}\,t_{e(b)} .
\]
Here \(\bar a\) reverses the very same bond. For \(t_e\ge r(\beta_e)\) and spectral radius \(\rho(B_t)<1\),
\[
                         1\le Z_*\le\det(I-B_t)^{-2}.                  \tag{1}
\]
Both sides equal one on a forest. Two explicit choices of \(t\) are
\[
        t=\beta/4,\qquad
        t=\widehat t(\beta)=\frac{\beta(48+\beta^2)}{192+12\beta^2}.   \tag{2}
\]
On the full periodic isotropic SU(2) Wilson boxes \(B=(2,4,4,4)\) and \(D=(4,4,4,4)\), in any short-axis orientation, (1) and YM-R129 imply
\[
 \begin{array}{ll}
 2\log Z(B)-\log Z(D)<1/80 & (0\le\beta\le0.370),\\
 2\log Z(B)-\log Z(D)<1/45 & (0\le\beta\le0.395).
 \end{array}                                                         \tag{3}
\]
The earlier sufficient endpoints from YM-R129 were \(0.326\) and \(0.348\).

## Labels

Finite-graph paper theorem and exact rational finite-volume certificate. The comparison uses the full physical transfer and the normalized diagonal reduction of YM-R129. Independent family review is pending.

## Evidence

### The normalized single bond

Identify \(S^3\) with the unit quaternions \(g\in SU(2)\). The dot product is \(\operatorname{ReTr}(g_v^{-1}g_w)/2\). Let \(D^\ell\) be the action on \(\operatorname{Sym}^{\ell}\mathbb C^2\) of dimension \(d_\ell=\ell+1\), and let \(\chi_\ell=\operatorname{Tr} D^\ell\). The convolution kernel has the expansion
\[
 \frac{e^{\beta\operatorname{ReTr}(g)/2}}{c(\beta)}
       =\sum_{\ell\ge0}d_\ell a_\ell(\beta)\chi_\ell(g),\qquad
 a_\ell(\beta)=I_{\ell+1}(\beta)/I_1(\beta).
\]
At zero coupling \(a_0=1\) and all higher coefficients vanish. For a class angle \(\theta\in[0,\pi]\) the Haar measure is \(2\sin^2\theta\,d\theta/\pi\) and \(\chi_\ell=\sin((\ell+1)\theta)/\sin\theta\). The character coefficient before division by \(c\) is \(I_\ell-I_{\ell+2}=2(\ell+1)I_{\ell+1}/\beta\) by the cosine integral and recurrence. In particular the degree-zero coefficient is exactly \(c\). By Schur orthogonality the convolution eigenvalue on the \(d_\ell^2\) matrix coefficients is \(a_\ell\). This is the probability-Haar convention and the Wilson exponent \(\beta\,\operatorname{Tr}(g)/2\) used in the published SU(2) formula. [Langelage and Philipsen, JHEP 2010, Eqs. (9), (11)–(14), published version](https://arxiv.org/pdf/0911.2577v2#page=5). [NIST DLMF, Fourier expansion 10.35.2](https://dlmf.nist.gov/10.35.E2).

Write \(b_\ell=d_\ell a_\ell\). The positive power series of \(I_n\) and \((m+\ell+1)!\ge(m+1)!(\ell+1)!\) show \(b_\ell\le(\beta/2)^\ell/\ell!\) for \(\beta\ge0\). Together with \(|\chi_\ell|\le d_\ell\), this makes the original edge expansion absolutely and uniformly convergent at every finite coupling, including all products on \(G\). [NIST DLMF, defining series 10.25.2](https://dlmf.nist.gov/10.25.E2).

### Haar integration and the two matrix indices

Use the real unnormalized alternating tensor \(\epsilon_{01}=1,\ \epsilon_{10}=-1\), zero otherwise. A perfect matching \(\pi\) of \(2k\) labeled slots gives a tensor \(\epsilon_\pi\) by multiplying an epsilon with indices in increasing slot order for each pair. Probability Haar measure gives
\[
 \int g^{\otimes 2k}\,dg
       =\frac{1}{(k+1)!}\sum_\pi|\epsilon_\pi\rangle\langle\epsilon_\pi|. \tag{4}
\]
Odd tensor powers integrate to zero by the central element \(-I\). To prove (4), write \(g=u_0 I+i\sum_{j=1}^3u_j\sigma_j\) in terms of Pauli matrices. For a complex two-by-two matrix \(X\), the sum of the squares of the four coefficients of \(\operatorname{Tr}(gX)\) as a linear function of \(u\) equals \(4\det X\), by the Pauli matrix identities. For real \(z\) rotation invariance gives \(\mathbb E e^{z\cdot u}=c(|z|)\). Its moment polynomials extend to complex \(z\), giving
\[
     \int e^{\operatorname{Tr}(gX)}\,dg
       =\sum_{k\ge0}\frac{(\det X)^k}{k!(k+1)!}.
\]
Set \(X=\sum_i t_i x_i y_i^*\), with \(x_i,y_i\in\mathbb C^2\). The determinant is \(\sum_{i<j}t_it_j\det[x_i,x_j]\overline{\det[y_i,y_j]}\) by the two-row Cauchy–Binet identity. The coefficient of \(t_1\cdots t_{2k}\) has one term per matching with multiplicity \(k!\), proving (4) on decomposable vectors and hence on the tensor space. A derivation of the underlying uniform spherical moment formula from a Gaussian radius is also available. [Vignat and Bhatnagar, §3, uniform sphere in \(\mathbb R^n\)](https://arxiv.org/pdf/0709.1999v1#page=2).

Fix the integers \(\ell_e\) in the edge expansion. Orient each geometric bond once. Its character is
\[
 \chi_{\ell}(g_v^{-1}g_w)=
       \sum_{i,j}\overline{D^\ell(g_v)_{ij}}\,D^\ell(g_w)_{ij}.
\]
Take a real orthonormal basis of the symmetric power in the standard tensor basis. In the row-index contraction along an edge, summation over \(i\) inserts the symmetric projector \(S_\ell=\frac1{\ell!}\sum_{\sigma}P_\sigma\) between the two ends. Summation over \(j\) inserts a second copy in the column-index contraction. At each conjugated fundamental incidence use \(\bar g=JgJ^{-1}\), \(J=(\epsilon_{ij})\). This change of basis inserts \(J\) or its transpose on the external row and column wires of that incidence. Thus every strand of every edge carries an alternating wire in each index contraction. The \(J\)'s commute with permutations of the parallel tensor factors. This manipulation is local to each incidence and works for an odd cycle.

At a vertex of \(2k_v=\sum_{e\ni v}\ell_e\) incidences, use (4). Any odd total gives zero. For even totals (4) couples the *same* \(\pi_v\) in the row and column factors. The resulting character integral is exactly
\[
 \frac{1}{\prod_v(k_v+1)!}\sum_{\pi=(\pi_v)} |A_\pi|^2.              \tag{5}
\]
Here \(A_\pi\) is the scalar contraction of all \(\epsilon_{\pi_v}\) with the row wires \(J^{\otimes\ell_e} S_{\ell_e}\) on the edges, up to harmless transposes fixed by the chosen orientation. Indeed the row indices contract with these wires and the column indices contract with their conjugates: on a conjugated incidence the column index of \(J^{-1}=J^*\) supplies the conjugate row coefficient with the same external/internal order. The product is an absolute square. In particular each character integral is nonnegative, and the all-zero representation gives the lower bound one.

If \(\pi_v\) pairs two strands of the *same bond*, interchanging them changes the sign of its alternating tensor while preserving the symmetric edge projection. Its amplitude vanishes. Retain only pairings in which every matched pair uses two different geometric bonds. For a remaining pairing, expand each \(S_{\ell_e}\) as an average over permutations and write \(A_\pi=\mathbb E_\sigma A_{\pi,\sigma}\). Equation (5) originally contains two independent permutation sums, one in each index contraction. Jensen gives
\[
                    |A_\pi|^2\le\mathbb E_\sigma|A_{\pi,\sigma}|^2.
\]
For a fixed permutation on each edge, the diagram is a disjoint union of loops. Each passage across a bond uses one \(J\), and the next matched pair at a vertex uses another \(J\), with the allowed transposes and reversals. The loop contraction is the trace of an even product of \(J\)'s up to signs, hence has modulus two since \(J^T=-J,\ J^2=-I\). It follows that \(|A_{\pi,\sigma}|^2=4^{L(\pi,\sigma)}\) for \(L\) component loops. For fixed \(\sigma\), relabel slots at one end of each bond to absorb its permutation. This bijects the retained pairings with themselves, and \(L(\pi,\sigma)\) becomes the loop count \(L(\pi)\) for identity wiring. The permutation averages now drop out after summation. Performing the same-bond cancellation before Jensen is essential.

### Coefficients after the cancellation

With \(k_v\) as above, the surviving upper sum is
\[
 \sum_{\ell}\frac{\prod_e d_{\ell_e}a_{\ell_e}(\beta_e)}
                      {\prod_v(k_v+1)!}
                 \sum_{\pi\ {\rm retained}}4^{L(\pi)}.                \tag{6}
\]
The elementary bound \((k+1)!\ge2^k\), the estimate on \(b_\ell\), and \(\sum_v k_v=\sum_e\ell_e\) bound its prefactor by \(\prod_e(\beta_e/4)^{\ell_e}/\ell_e!\).

For the stronger comparison, every retained pairing at \(v\) has \(\ell_e\le k_v\) on each incident bond. Under \(0\le m_i\le k,\ \sum_i m_i=2k\), the product \(\prod_i(m_i+1)!\) is at most \(((k+1)!)^2\). Indeed moving one unit from \(0<a\le b<k\) to the larger entry multiplies the product by \((b+2)/(a+1)>1\). The maximum fills two entries to \(k\), and \(k=0\) gives equality. Multiplying over vertices and taking square roots yields
\[
 \prod_v (k_v+1)!\ \ge\ \prod_e(\ell_e+1)! .
\]
Consequently the prefactor of (6) is at most \(\prod_e a_{\ell_e}(\beta_e)/\ell_e!\).

For \(\beta>0\) set \(r_j=I_{j+1}(\beta)/I_j(\beta)\), \(j\ge1\). The Bessel recurrence gives \(r_j'=1-(2j+1)r_j/\beta-r_j^2\), and \(r_j\sim\beta/[2(j+1)]\) at zero. If \(j>h\ge1\), the difference \(r_j-r_h\) begins negative. At any hypothetical first zero its derivative would be \(-2(j-h)r_h/\beta<0\), a contradiction. Thus \(a_\ell=\prod_{j=1}^\ell r_j\le r_1^\ell\). Also \(r_1=c'/c\) and \(r_1'\) is the variance of \(u_0\) under the tilted sphere law, so \(r_1\) is increasing. The recurrence \(r_j=\beta/(2(j+1)+\beta r_{j+1})\) yields \(r_3\le\beta/8,\ r_2\ge\beta/(6+\beta^2/8)\), hence \(r_1\le\widehat t\le\beta/4\). The derivative of \(\widehat t\) is positive, with numerator \(9216+12\beta^4\) over \((192+12\beta^2)^2\). All inequalities extend to zero. [NIST DLMF, recurrences and derivatives 10.29.1–2](https://dlmf.nist.gov/10.29#i). [Baricz, Theorem 2.1, the Turán inequality for the positive-axis modified Bessel functions](https://www.cambridge.org/core/journals/bulletin-of-the-australian-mathematical-society/article/turan-type-inequalities-for-modified-bessel-functions/4B0B426A0395CFF83D07657E126CA997).

### Counting loops on oriented bonds

It remains to sum
\[
  \sum_{\ell}\prod_e\frac{t_e^{\ell_e}}{\ell_e!}
           \sum_{\pi\ {\rm retained}}4^{L(\pi)}
    = \exp\!\left(\sum_{n\ge1}\frac{4}{2n}\operatorname{Tr} B_t^n\right)
    = \det(I-B_t)^{-2}.                                               \tag{7}
\]
For a fixed monomial in \(t_e\), first label all \(\ell_e\) occurrences of each geometric bond distinctly. Traversing a paired component and joining equal labels across the bonds produces a cyclically nonbacktracking word. Conversely an ordered list of rooted, oriented words, with the bond occurrences labeled bijectively, specifies all paired slots. A component of length \(n\) has \(2n\) choices of orientation and first occurrence, and \(m\) components can be ordered \(m!\) ways. Dividing by those factors in the exponential and by the \(\ell_e!\) labelings gives exactly the left side. Distinct labels justify the count even when a word is a repeated power or two components have the same geometric walk. The trace counts both directions and the cyclic closing transition. The equalities first hold coefficientwise. For nonnegative \(t\) and \(\rho(B_t)<1\) the logarithmic trace series converges absolutely, and its coefficients show entrywise monotonicity. This also proves convergence of (6) in the stated comparison region. The finite-matrix trace identity follows by summing \(-\log(1-z)\) over the eigenvalues, with multiplicities. The oriented-bond and vertex determinant formulas have classical combinatorial proofs. [Foata and Zeilberger, Eqs. (1.2)–(1.3), weighted cycles and Bass reduction](https://arxiv.org/pdf/math/9806037v1#page=2).

### Tiny graph controls

A leaf integrates exactly to one in the normalized model, and the forward matrix of a forest is nilpotent. On a single cycle of length \(n\), Schur orthogonality or the convolution trace gives \(Z_*=\sum_{\ell\ge0}d_\ell^2\prod_{e}a_\ell(\beta_e)\). For \(s=\prod_e r(\beta_e)<1\), this is at most \((1+s)/(1-s)^3\le(1-s)^{-4}\). The two orientations alone give \(\det(I-B_r)=(1-s)^2\).

On two parallel bonds of equal coupling, \(Z_*=c(2\beta)/c(\beta)^2>1\) for \(\beta>0\) by strict Cauchy–Schwarz. Forbidding a return to the previous *vertex* would incorrectly give one on this graph. The exact control at \(\beta=1/2\) encloses both Bessel functions by their positive series and a geometric remainder. On length-two, triangle, and square cycles, direct integration of the product of the fundamental characters gives \(2^{2-n}\). Each edge contributes twice the coordinate dot product and each vertex integrates two coordinates to \(\delta_{ij}/4\). These tests exercise both parities.

On five parallel bonds joining two vertices, take degrees \((2,1,1,1,1)\). Character fusion gives \(\int\chi_2\chi_1^4=3\), since \(\chi_1^4=2\chi_0+3\chi_2+\chi_4\). In the two-index calculation, each vertex has six slots, with local denominator \(4!=24\); the doubled bond supplies the projector \((I+(12))/2\). The explicit signed tensor sums give 3 before Jensen and \(7/2\) after Jensen and same-bond exclusions, with 144 admissible pairs of vertex matchings showing strict slack. This checks the order of the cancellation and the distinction between the two independent sums and the single averaged square. The first three even frame traces are \(1,2,5\).

### Wilson trace and the torus calculation

Use the probability-Haar normalization of YM-R129. The full physical transfer \(T=hPKPh\) dominates \(|h\rangle\langle h|\) with \(\|h\|=1\). With eigenvalues \(\lambda_0\ge\lambda_1\ge\cdots\ge0\) and \(s_j=\sum_{i>0}(\lambda_i/\lambda_0)^j\), its normalized electric diagonal \(D(X)\) satisfies
\[
 s_1\le\operatorname{Tr}T-1=\int h(X)^2D(X)\,dX-1\le Z_*-1 .
\]
In the last step YM-R129 expands the twisted O(4) integral at each bond. Pairings of site moments produce traces of orthogonal holonomies of modulus at most four, each attaining four at identity. This bounds every \(D(X)\) by the ferromagnetic partition with its exact one-bond denominators. Positivity gives \(s_2\le s_1^2\), so the periodic cost obeys
\[
 \kappa(2)=2\log(1+s_2)-\log(1+s_4)
          \le 2\big(\det(I-B_t)^{-2}-1\big)^2 .                      \tag{8}
\]

At uniform \(t\) on the cubic \(4^3\) torus, \(\rho(B_t)=5t\) by the row sums. With \(A\) the vertex adjacency and \(D_{\rm deg}\) the degree matrix, let \(H,T_0\) be the vertex-by-arc head and tail indicators and \(J_0\) arc reversal. Then \(B_1=H^\mathsf T T_0-J_0\), \(T_0 H^\mathsf T=A\), and \(T_0J_0 H^\mathsf T=D_{\rm deg}\). Factoring \(I+tJ_0\), using its inverse \((I-tJ_0)/(1-t^2)\), and interchanging the rectangular factors in \(\det(I-UV)=\det(I-VU)\) gives
\[
 \det(I-B_t)=(1-t^2)^{|E|-|V|}\det(I-tA+t^2(D_{\rm deg}-I)).
\]
There are 64 vertices and 192 bonds. Each coordinate cycle contributes Fourier eigenvalues \(2,0,0,-2\); taking the sums in three coordinates gives eigenvalues \(6-2j\) with multiplicities \(\binom6j\). Thus
\[
 \det(I-B_t)=(1-t^2)^{128}\prod_{j=0}^6
       (1-(6-2j)t+5t^2)^{\binom6j}.
\]
Direct integer walks through length eight reproduce the Bass traces, including \(\operatorname{Tr}B_1^4=1920\) from 192 elementary squares and 48 straight winding cycles.

The registered exact rational gate compared (8) strictly with each threshold at \(\beta=m/1000,\ 0\le m\le500\). Positivity and monotonicity of (7) and (2) justify binary search and the full real intervals below each passing endpoint. The upper and lower numbers below are directed decimal roundings of the exact sufficient cost at adjacent grid points.

| Weight | Threshold | Last pass \(\beta\) | Upper at pass | First fail \(\beta\) | Lower at fail |
|---|---:|---:|---:|---:|---:|
| \(\beta/4\) | \(1/80\) | 0.367 | 0.012230919567 | 0.368 | 0.012526865819 |
| \(\widehat t\) | \(1/80\) | 0.370 | 0.012499176021 | 0.371 | 0.012795922000 |
| \(\beta/4\) | \(1/45\) | 0.392 | 0.021953693737 | 0.393 | 0.022461964526 |
| \(\widehat t\) | \(1/45\) | 0.395 | 0.022184573039 | 0.396 | 0.022687838139 |

From `Rust/exact-transfer` run `cargo run --offline --example ym_r131_nonbacktracking`. Registrations `6abb84df` and `02deb3e0` precede the exact arithmetic. The full stdout accompanies the registrations in `ledger/evidence/YM-R131/check.txt`.

## Not done / not checked

The first failing grid point tests the chosen sufficient bound. The physical threshold and the optimal comparison remain undetermined. At fixed admissible \(t>0\) on a cubic spatial torus of side \(L\ge4\), the elementary plaquettes alone give \(\log\det(I-B_t)^{-2}\ge 4(3L^3)t^4\) from the \(n=4\) term in (7). Separately, the paper result YM-R130 gives \(\operatorname{Tr}T\ge(1+r(\beta)^4/(1+\beta))^{L^3/4}\) on even \(L\ge4\) under the same normalization. That obstruction applies already to the exact magnetic average in this one-step rank-one estimate. It places no lower bound on physical \(s_j\) from these arguments. Equation (3) is a fixed small-box strong-coupling seed. A returning continuum trajectory, a volume-uniform purity estimate, and the continuum mass gap remain open here.
