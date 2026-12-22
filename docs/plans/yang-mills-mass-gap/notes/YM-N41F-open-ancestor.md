# YM-N41F — direct all-ancestor invariant Fourier coefficient extraction

## Target and scope

D0d recovered the complete cap-one invariant polynomials by exact evaluations and interpolation. The two independently derived extraction tables agree in all 594 fields (99 invariant coefficients for each of M,Z,U,V,U0,V0). At the physical cap two the dimension is 1359, and at cap three it is 8470. Repeating the full physical corner computation that many times would be avoidable. The exact design here leaves the three ancestor representation matrices open in the contraction, fuses their paired spins in each raw second moment, and directly accumulates the scalar invariant Fourier coefficients. It also gives a sparse exact conversion to the D0d scalar/dot/orientation polynomial basis without a new physical sampling system.

Use the established E0 averaged symmetric-power trace and dual convention, E1 common-frame coefficients, E2 rectangular modular contractions, and E2c-color-stream rational singlet normalization. All statements below concern the finite rim cutoff with fixed exact rational central coefficient table. There is no new execution or claim of a uniform physical row inequality.

## 1. Open ancestor coefficients and six polynomial moments

Let \(n_i\le K\) be the twice-spin on rim i (the three rims 12,13,23), and write \(x_i\) for its ancestor quaternion. Fix a triple \(\mathbf n=(n_1,n_2,n_3)\). Instead of evaluating \(D^{n_i}(x_i)\) in the character factor, expand its trace pairing
\[
 \operatorname{Tr}(D^{n_i}(x_i)D^{n_i}(W_i))
   =\sum_{p_i,q_i}D^{n_i}_{p_iq_i}(x_i)D^{n_i}_{q_ip_i}(W_i).
\]
Here W_i includes the exact orientation inverses and relative frames used by E1; keep every other factor and electric rim coefficient unchanged. Thus, writing \(I=((p_i,q_i))_{i=1}^3\),
\[
 H_x(g,Y)=\sum_{\mathbf n,I} X_{\mathbf n,I}(x)\,
              H_{\mathbf n,I}(g,Y),\qquad
 X_{\mathbf n,I}(x)=\prod_{i=1}^3 D^{n_i}_{p_iq_i}(x_i).        \tag{1}
\]
The coefficients \(H_{\mathbf n,I}\) are the same local-frame-integrated E1 spin tensors but without ancestor matrix evaluation. The fixed-\(\mathbf n\) rim contribution contains \(\prod_i (n_i+1)\alpha_{n_i}^2\) once. An implementation can generate selected I rows by replacing the ancestor matrix lookup of the trace with the unit matrix-entry selector on each rim. This is a coefficient-extraction operation on the multilinear trace, not a set of physical unit-quaternion fixtures. Retain all shared-frame degrees through \(n_1+n_2+2n_3\) in a single replica, all E0 intermediate channels, and the three actual output rim labels.

Let \(PH_{\mathbf n,I}=P_Y H_{\mathbf n,I}\) in the exact E1 compact common-color basis. The moments are the same finite bilinear expressions as E2, now with an open ancestor index I. Write \(h^g_{\mathbf n,I}=\mathbb E_YH_{\mathbf n,I}\), \(h^Y_{\mathbf n,I}=\mathbb E_gH_{\mathbf n,I}\), \(h^P_{\mathbf n,I}=\mathbb E_g PH_{\mathbf n,I}\). For each pair \((\mathbf n,I),(\mathbf m,J)\), the coefficient of \(X_{\mathbf n,I} X_{\mathbf m,J}\) in the second moments is exactly

| Moment | Pair contraction |
|---|---|
| Z | \(\mathbb E_g h^g_{\mathbf n,I}(g) h^g_{\mathbf m,J}(g)\) |
| U | \(\mathbb E_Y h^Y_{\mathbf n,I}(Y) h^Y_{\mathbf m,J}(Y)\) |
| V | \(\mathbb E_{g,Y} H_{\mathbf n,I}(g,Y)H_{\mathbf m,J}(g,Y)\) |
| U0 | \(\mathbb E_Y h^P_{\mathbf n,I}(Y)h^P_{\mathbf m,J}(Y)\) |
| V0 | \(\mathbb E_{g,Y} PH_{\mathbf n,I}(g,Y)PH_{\mathbf m,J}(g,Y)\) |

These use true same versus independent shared-frame integrations, and the actual common output color projection, not separate rotations of the individual rims. M has the single-replica coefficient \(\mathbb E_{g,Y}H_{\mathbf n,I}\). All five pair contractions are bilinear, not Hermitian. The projection identity used for U0,V0 is valid algebraically also for a formal signed central table because the group action preserves the pairing and Haar averaging is idempotent. Thus the fixed spin cutoff moments are polynomials of separate ancestor degree at most K for M and 2K for the others.

## 2. Fuse the ancestor pairs and directly extract the unique invariant color coefficient

For each rim independently, the exact E0 product decomposition is
\[
 D^{n}_{pq}(x)D^{m}_{p'q'}(x)
  =\sum_{j,a,b}
       C_j[(p,p'),a]D^j_{ab}(x) B_j[b,(q,q')].               \tag{2}
\]
The spin \(j\) ranges from \(|n-m|\) to \(n+m\) in steps of two. Here \(C_j,B_j\) are the same exact embedding and dual as E0 for the pair of spins n,m, with their proper averaged monomial metric. For the ancestor color change use \(t_b=(-1)^b\binom jb\) and E1's exact formula
\[
 D^j_{ab}(x)=t_b^{-1}\sum_{R,A}C_R^{j,j}[(a,j-b),A] f^j_{R,A}(x).
\]
Equations (2) and this relation give the local map from each pair of ancestor matrix entries to open ancestor color coefficient,
\[
 L_{n,m}^{j,R,A}[(p,q),(p',q')]=
   \sum_{a,b} C_j^{n,m}[(p,p'),a]\,
         B_j^{n,m}[b,(q,q')]\, t_b^{-1}
         C_R^{j,j}[(a,j-b),A].                              \tag{3}
\]
Only the magnetic weights allowed by the intertwiners occur. For each j, the two magnetic indices are fixed by pair weights (one a and one b, if admissible); each R then fixes A. Thus (3) is sparse and can be enumerated from the E0 product-terms and color-forward maps without a dense matrix transform.

For three output ancestor degrees \(\mathbf j=(j_1,j_2,j_3)\), each color \(R_i\) is even in \(0,\ldots,2j_i\). Simultaneous conjugation invariance of all six raw moments follows by conjugating every ancestor, all integrated frames and output chords, and the common rotation; each central coefficient law and Haar law is preserved. Therefore it suffices to project the three ancestor colors onto their common singlet. For an admissible triangle of colors \(\mathbf R\), use the exact E1 singlet column \(I^{\mathbf R}_{A_1,A_2,A_3}\) and its metric dual J. The invariant basis function is
\[
 F_{\mathbf j,\mathbf R}(x)=
 \sum_A J_A^{\mathbf R}\prod_i f^{j_i}_{R_i,A_i}(x_i).
\]
The scalar coefficient of this invariant for an ancestor color coefficient column \(c_A\) is the plain bilinear extraction \(\sum_A c_AI_A^{\mathbf R}\). It is the same column/dual convention as E1's compact output projection. Projecting each partial coefficient before summing is legitimate by linearity and invariance of the final polynomial. Do not replace the singlet by a Euclidean-normalized vector, or close each ancestor color separately.

For each raw pair-contraction tile entry of Section 1, multiply the three local sparse factors (3), multiply by the appropriate singlet column entry, and accumulate directly into its unique key
\[
 \ell=(j_1,j_2,j_3,R_1,R_2,R_3).
\]
Nonadmissible color triangles have zero singlet. For M use the single-ancestor color-forward map and the same singlet extraction; its \(j_i\le K\) coefficients can be embedded in the common \(j_i\le2K\) table with exact zeros outside its degree range.

This yields a full exact Fourier expansion
\[
 \mathrm{moment}(x)=\sum_{\ell} z_{\ell} F_{\ell}(x).
\]
By Peter–Weyl and the multiplicity-free local conjugation decomposition of \(V_j\otimes V_j^*\), these invariant basis functions are linearly independent and mutually orthogonal for the Hermitian product Haar inner product on the three ancestors. Distinct j are orthogonal by Peter–Weyl; after fixing j, distinct color triples are orthogonal as distinct irreducibles of the three separate conjugation actions; the common singlet is one-dimensional for each admissible triangle. The functions have nonzero norm by the nonzero singlet dual. Completeness for the allowed degrees follows from the same decomposition and the fact that homogeneous polynomial matrix coefficients up to j span the restrictions of coordinate polynomials of degree at most j on the unit quaternion sphere.

Putting \(r_i=R_i/2\), the number of coefficient keys for maximum ancestor degree J is
\[
 \sum_{r_1,r_2,r_3=0}^{J}
    \mathbf1_{\{|r_1-r_2|\le r_3\le r_1+r_2\}}
       \prod_{i=1}^3(J-r_i+1).
\]
For J=2K this gives 99, 1359 and 8470 for K=1,2,3, respectively. The three multiplicity factors count all original ancestor degrees \(j_i=r_i,\ldots,J\). No relative orientation sector is lost.

## 3. Sparse exact conversion to the D0d invariant chart

The coefficient table can be converted exactly to the D0d monomials in the scalar components \(a_i\), pair vector dots \(p_{ij}=\vec v_i\cdot\vec v_j\), and signed orientation \(\omega=\vec v_1\cdot(\vec v_2\times\vec v_3)\), with \(\omega\) exponent zero or one. This conversion is a small polynomial-algebra computation per Fourier invariant, independent of the costly physical tensor moments.

### 3.1. Local radial harmonic factor

Write \(x=(a,\vec v)\), \(s=\vec v\cdot\vec v\). The E0 spin-j matrix entries are homogeneous harmonic polynomials of degree j in the four quaternion coordinates. One justification is the ordinary SU(2) Casimir eigenvalue \(j(j+2)\) of its matrix coefficients on the round unit three-sphere (fundamental degree one has eigenvalue three); the homogeneous radial extension of degree j is harmonic in four Euclidean dimensions. The averaged basis is obtained by a constant linear change of the same matrix coefficients. The degree-j harmonic space under conjugation decomposes once into each three-dimensional angular momentum \(r=0,\ldots,j\), i.e. color \(R=2r\), as also given by E0.

On such a local color component, the radial polynomial normalized to have leading coefficient one is
\[
 P_{j,r}(a,s)=\sum_{k=0}^{\lfloor(j-r)/2\rfloor}
      c_k a^{j-r-2k}s^k,\quad
 c_0=1,\quad
 c_k=-c_{k-1}\frac{(j-r-2k+2)(j-r-2k+1)}
                       {2k(2r+2k+1)}.                       \tag{4}
\]
In fact multiply by a degree-r solid harmonic \(Y_r(\vec v)\). The four-dimensional Laplacian is \(\partial_a^2+\Delta_{\vec v}\), and \(\Delta_{\vec v}(s^kY_r)=2k(2r+2k+1)s^{k-1}Y_r\). This proves the recurrence and harmonicity, while the leading a-power proves nonvanishing. Thus the local color basis \(f^j_{2r,A}(x)\) belongs to the unique copy of the span of \(P_{j,r}(a,s)Y_{r,A}(\vec v)\). We need not fix a magnetic phase convention for the solid harmonics because a full invariant may be normalized directly below using its exact E0 basis.

### 3.2. Invariant trilinear solid harmonic

Given an admissible triple \(r_1,r_2,r_3\), let \(\epsilon\) be the parity of \(r_1+r_2+r_3\) (zero or one). With \(p=p_{12},q=p_{13},r=p_{23}\) in the D0d chart, define the raw invariant
\[
 A_{\mathbf r}=
 \omega^\epsilon p_{12}^{(r_1+r_2-r_3-\epsilon)/2}
 p_{13}^{(r_1+r_3-r_2-\epsilon)/2}
 p_{23}^{(r_2+r_3-r_1-\epsilon)/2}.                          \tag{5}
\]
The exponents are nonnegative integers by the triangle rule and parity; for the odd case every relevant triangle difference is odd and hence at least one. Apply the three separate harmonic projectors on the vector variables. For a homogeneous polynomial of degree n in a vector of dimension three, the exact projector is
\[
 \mathsf H_n P=\sum_{k=0}^{\lfloor n/2\rfloor}
       b_k s^k\Delta^k P,\quad b_0=1,\quad
 b_k=-b_{k-1}/[2k(2n-2k+1)] .
\]
The recurrence follows by applying the Laplacian to \(s^k\Delta^kP\), canceling its neighboring terms. The result is harmonic and differs from P by a multiple of s. Since it fixes harmonic P, it is the required projection. These projectors preserve rotation invariance, and
\[
 A_{\mathbf r}^{\rm harm}
 =\mathsf H_{r_1}^{(1)}\mathsf H_{r_2}^{(2)}\mathsf H_{r_3}^{(3)}A_{\mathbf r}
\]
is proportional to the single trivalent invariant in the product of the three spin-r solid harmonic spaces. It is nonzero: on three complex null vectors
\[
 v_1=(1,i,0),\qquad v_2=(1,0,i),\qquad v_3=(0,1,i)
\]
all \(s_i=0\), all pair dots \(1,i,-1\) are nonzero, and \(\omega=1-i\ne0\). Every positive-k correction from a harmonic projector carries its own \(s_i\); at these vectors the result is exactly the nonzero (5).

There is a convenient direct invariant-ring implementation of these Laplacians, avoiding Cartesian expansion. For vector i and the two other indices j,k, the relevant part of the chain-rule operator is
\[
\begin{split}
 \Delta_i={}&6\partial_{s_i}+4s_i\partial_{s_i}^2
       +4p_{ij}\partial_{s_i}\partial_{p_{ij}}
       +4p_{ik}\partial_{s_i}\partial_{p_{ik}}
       +4\omega\partial_{s_i}\partial_\omega\\
       &+s_j\partial_{p_{ij}}^2+s_k\partial_{p_{ik}}^2
       +2p_{jk}\partial_{p_{ij}}\partial_{p_{ik}}
       +(s_js_k-p_{jk}^2)\partial_\omega^2 .
\end{split}                                                   \tag{6}
\]
For example \(\nabla_{v_i}s_i=2v_i\), \(\Delta_{v_i}s_i=6\), \(\nabla_{v_i}p_{ij}=v_j\), and \(\nabla_{v_i}\omega=\pm v_j\times v_k\). Its dot with \(v_i\) is always \(\omega\); the dots with \(v_j,v_k\) vanish; its squared norm is \(s_js_k-p_{jk}^2\). This proves all terms of (6). The remaining invariants are constant under \(v_i\) differentiation. Starting from (5) the \(\omega\) exponent stays zero or one; no hidden orientation-square term is lost.

### 3.3. Exact E0 normalization, reduction, and coefficient conversion

For each full Fourier key \(\ell=(\mathbf j,\mathbf R)\), the product of local radial factors (4) times \(A_{\mathbf r}^{\rm harm}\) is nonzero and spans the same unique invariant line as \(F_\ell\). Their exact ratio is a constant. Fix it **without physical evaluations**, by evaluating both finite polynomials at the three complex quaternions with scalar coordinates \(a_i=1\) and preceding complex null vectors \(v_i\). These lie in the complexified unit determinant group because \(a_i^2+s_i=1\). Every radial factor there equals one and \(A_{\mathbf r}^{\rm harm}\) equals the nonzero (5). Hence the normalization
\[
 \kappa_\ell=
   \frac{F_\ell(1,v_1;1,v_2;1,v_3)}{A_{\mathbf r}(v_1,v_2,v_3)}
\]
is an exact nonzero Gaussian rational computed from E0 spin polynomials and the fixed singlet dual, with no phase choice borrowed from a spherical harmonic table. It works also for the odd orientation invariants. Consequently the exact conversion column is
\[
 F_\ell(x)=\kappa_\ell\,
         \prod_i P_{j_i,r_i}(a_i,1-a_i^2)\,
         A_{\mathbf r}^{\rm harm}
          \big|_{s_i=1-a_i^2}.                              \tag{7}
\]
The right side is a sparse rational (or Gaussian rational) polynomial in the D0d invariant variables. Its separate degree in each quaternion is at most \(j_i\), even after the unit constraint substitution, so it lies in the established degree-limited D0d basis. It has orientation exponent at most one. Multiplying this exact conversion matrix by the directly extracted Fourier \(z_\ell\) gives the D0d chart coefficients. All actual real raw moments must have zero imaginary chart coefficients; individual Fourier coefficients and conversion columns may carry a Gaussian phase.

The only normalization evaluations of (7) are explicit spin polynomials at one fixed complex-null algebraic triple, per Fourier key, not a computation of H or six physical moments at that point. Equations (4)–(7) are therefore a direct symbolic alternative to dense point interpolation or a new exact 1359-by-1359 physical sampling solve.

## 4. Streamed device schedule and local memory

The fixed-label open tensor is larger than the one-ancestor H previously validated. Keep the ancestor indices in tiles instead of materializing all x/Y/g coefficient combinations. For fixed \(\mathbf n\), let \(d_{\mathbf n}=\prod_i(n_i+1)^2\), the number of ancestor entries and of corresponding fixed-rim output entries. Its shared-frame basis size is at most \(B(4K)=\sum_{j=0}^{4K}(j+1)^2\). The generator produces a tile of selected ancestor I rows at the fixed labels. For every fixed \((\mathbf n,\mathbf m)\) pair and pair of ancestor row tiles:

- Build the two open H blocks, applying the unchanged E1 nonshared frame integrations and complete shared recoupling. M is independently accumulated from the single-label tile after four means.
- For Z contract all Y mean maps on each tile first and pair the shared g coefficients through the rectangular shared Gram. For U first contract the g means, then apply the three rectangular Y Gram blocks from output label m to output label n. For V retain all Y and g coefficients and apply their same corresponding Gram blocks. Each pair-contraction output is a matrix of left versus right ancestor tile indices, obtained by bilinear matrix multiplication of a transformed tile and the other tile's transpose. Use the V0/E2 exact CSR axis maps and GEMM with transpose and no conjugation.
- For U0,V0 first form the compact projected H on its actual fixed-rim labels via E1, then apply the corresponding rectangular compact Gram and g mean/Gram. E2c-color-stream (3) permits compact Gram entries from three multiplicity Grams and singlet norms; verify this faster variant separately before use.
- As each resulting pair tile is generated, immediately use the sparse maps (3) and exact ancestor singlet coefficient to accumulate the finite \(z_\ell\) table. There is no need to store the full ancestor pair matrix. For clarity the formula sums ordered pairs; the symmetric bilinear relation under exchanging both replicas permits halving or paired-tile reuse only after an explicit regression of the multiplicities and diagonal cases.

The Y Gram is rectangular between different rim spins n_i,m_i, not a diagonal spin match. The central magnetic law mixes multiplicity labels; only actual conserved color/weight selection rules can delete a block. The shared g Gram uses the common full intermediate degree bound, including both replicas when pairing, rather than independently truncating the shared total to a rim spin. E0 exact local products already supply the necessary matrix element identity.

A full fixed-label Y by g tile row has at most \(d_{\mathbf n}B(4K)\) complex coefficients. For K=2, \(d_{\mathbf n}\le729\) and \(B(8)=285\). An ancestor row tile of size 16 occupies at most \(16\cdot729\cdot285\cdot8=26{,}593{,}920\) bytes per complex residue tensor. Two input and two work tiles need at most 106,375,680 bytes before local maps, projected arrays, partials, and output coefficients. At K=3, \(d_{\mathbf n}\le4096\), \(B(12)=819\); two-row tiles use 53,673,984 bytes each and four total 214,695,936 bytes before the separate costs. A future implementation must preflight actual allocations including all live tensors; these are useful tile candidates, not registered device allocations. The output table itself is only 1359 or 8470 coefficients per raw moment per prime. Exact generation of the many open H tiles can still dominate, particularly if repeatedly regenerating them for every partner tile. The design should hoist per-rim, nonshared-frame and g maps, reuse each left tile for multiple right tiles where memory allows, or use an explicitly registered sealed streamed tile spool. No disk or time feasibility is inferred from the local tile bound.

## 5. Pre-data exact arithmetic and coefficient-specific CRT range

The local immutable tensors are rational E0 embeddings, duals, central integrals, mean/Gram maps, electric rim coefficients, and singlet column/dual factors. For each local tensor family and fixed spin scope take a common integer clearing of all real/imaginary entries. In each multilinear contraction, the product of these clearings over its tensor **occurrences**, with each factor's correct multiplicity, is a proved clearing of all its coefficient outputs (finite sums cannot create denominators). Take the lcm over the six moment types and spin sectors after including the final ancestor map (3) and singlet extraction. A more efficient layerwise lcm is allowed when derived before acquisition. Repeated replicas, pair channels and projection factors must all be paid. This certificate can be generated from the exact local tensor families without first computing any physical ancestor scalar. If H tiles are generated on the host as exact rational tables instead, their input denominator inventory can be kept separately and the final contraction clearings computed by the same rule. Exclude primes dividing any denominator used by a modular step, and retain the actual prime product.

A bound on the physical polynomial value is not by itself a bound on arbitrary polynomial chart coefficients. For the directly extracted orthogonal Fourier coefficients however, the product Haar orthogonality proved above gives
\[
 |z_\ell|=\frac{|\langle F_\ell,\mathrm{moment}\rangle|}{\|F_\ell\|^2}
     \le \frac{\|\mathrm{moment}\|_{L^2(\text{Haar}^3)}}{\|F_\ell\|}.
\]
Use the uniform formal-polynomial supremum bound below 245 from the reviewed grid20 perturbation argument (2e2e18d2b) for K<=5 and the fixed isotropic coefficients. This bound applies on all real unit ancestors despite the signed rational coefficient law. Each \(\|F_\ell\|^2>0\) is rational and can be computed from the E0 coefficients and Haar Schur orthogonality. In the averaged basis with metric \(g_a=1/\binom{j}{a}\), the Hermitian squared Haar norm of \(D^j_{ab}\) is \(g_b/[g_a(j+1)]\); different entries are orthogonal. This follows by changing to orthonormal spin coordinates. Expand the small color/singlet map or use its corresponding local Gram factors to obtain exact positive norm squares, and choose directed rational upper bounds on \(245/\|F_\ell\|\). The product of the global integer clearing and the largest such coefficient bound gives a conservative absolute CRT numerator range for both components of every \(z_\ell\). Choose the actual admissible prime set strictly beyond twice that bound before measurement. The exact sparse chart conversion (7) may then be carried out after signed CRT reconstruction on Gaussian rationals; its extra denominators need not enlarge the modular coefficient range if used only after reconstruction.

This coefficient-specific bound avoids a false inference from small physical function values to small chart monomial coefficients. Nor should the fixed-ancestor denominator formula be copied unchanged: open ancestor coefficient mappings (3) and the exact singlet extraction add rational factors that must be included in the new preflight.

## 6. Implementation sequence and independent controls

1. **Paper check first.** Independently audit the E0 product/dual map (3), the ancestor common projection, unique harmonic decomposition, exact invariant differential operator (6), and normalization (7). No device use.
2. **Exact basis conversion.** Freeze an independent symbolic reader of the Fourier-to-invariant conversion. On cap one, verify every one of the 99 Fourier basis columns against direct E0 evaluation/Cartesian polynomial expansion at the same exact D0d basis convention, including odd orientation. This check need not evaluate any Wilson moment. The conversion alone is also accessible at cap two and three by small polynomial algebra.
3. **Cap-one open-ancestor coefficient control.** Freeze two independent implementations of the full six-moment coefficient extraction, one using open ancestor spin tiles and singlet fusion, the other direct coordinate-polynomial tensor contraction or another independent source. No reading the D0d coefficient values before source freeze. Predict all 594 resulting invariant-chart fields agree exactly with the already independently verified D0d polynomials; M has zeros in the 84 forbidden degree columns, all held-out physical fixtures match and the symbolic orientation contrast passes. Explicit mutations: delete the highest pair spin j=2 in a pair of fundamental ancestors, drop the odd orientation color, separately project each ancestor color, reverse the ancestor dual or conjugate the bilinear moment. At least one registered control should detect each applicable mutation, or the affected test remains unresolved. Compare all six exact Fourier coefficients as well as chart values between new readers when they use the same normalization.
4. **Capacity pilot before a full larger sweep.** For cap two, freeze selected complete fixed \((\mathbf n,\mathbf m)\) and ancestor row tile cases, explicit device/RSS/wall bounds, exact local denominator/prime inventory, and independent reader. Record actual nonzeros, time, memory, amount of intermediate reuse and all channel maxima. This shows whether the planned tile sizes and generator are feasible; it does not authorize truncating any input or fusion channel.
5. **Full cap-two extraction.** If the capacity and control gates pass, register the complete ordered fixed-spin sector partition and all open tiles, six exact coefficient outputs, and the complete prime/clearing/absolute-bound certificate before acquisition. Independently comparison-test the recovered polynomial on the recently planned full cap-two physical rational fixture from E2c-host/E2d and additional prospectively fixed direct exact cap-two ancestor fixtures of different orientation/shape. The full independent generation and all-ancestor coefficient audit are still needed; a known-target cap-one regression or agreement at a few cap-two points cannot by itself certify all coefficients.
6. **Uniform chart proof.** After exact coefficient extraction and cross-family review, add the already validated grid rounding and omitted-rim charges to the complete degree-2K polynomials. Reuse the D0d invariant-domain cover with prospectively reviewed higher-degree range arithmetic. Prove the actual signed row inequalities uniformly; if sufficient separated thresholds fail, the full joined geometry may still pass. Gluing/scale and the physical continuum estimate remain later distinct proof obligations.

No new computation is run by this packet. Its contribution is the exact direct invariant coefficient formula, sparse chart conversion, and a streamed implementation path that avoids repeated full physical ancestor evaluations.
