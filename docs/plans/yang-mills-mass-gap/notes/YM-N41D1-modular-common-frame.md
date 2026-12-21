# YM-N41D1. Modular CUDA primitive for the common-frame moments

**Status:** implementation packet and uncompiled CUDA C++ primitive, no measurements. Base: N41 at 224130978. Inputs read for this design were the common-frame moment registration, N41's shared-edge formulas, N38e's integer spinor conventions, and R428c's CUDA contraction layout. No primary D0b reader source or cap-one data was inspected when forming this design. The new implementation is to be verified independently at cap two before any cap-five acquisition.

## 1. Target and representation

Produce the six unnormalized moments \(M,Z,U,V,U_0,V_0\) of N41-D0 Section 1 on a single open corner and ultimately their directed, full-rim enclosure. These are the exact signed inputs for N41 (16). A cap \(K\) restricts the three **rim** spins \(n_i\) to \(0,\ldots,K\). No internal radial, shared-frame, or common-color label is restricted to \(K\).

Use the orbit-sum basis of \(V_n=\operatorname{Sym}^n\mathbb C^2\): \(v_i\) is the sum of all binary tensors with \(i\) ones, \(0\le i\le n\). The norm squared is \(N_n(i)=\binom ni\). For a fundamental matrix \(g\),

\[
 D^n_{ij}(g)=\sum_r \binom{i}{r}\binom{n-i}{j-r}
    g_{00}^{n-i-j+r}g_{01}^{j-r}g_{10}^{i-r}g_{11}^r .           \tag{1}
\]

The sum is over valid nonnegative exponents and binomial arguments. It is homogeneous of degree \(n\) in the four quaternion coordinates, with Gaussian-integer coefficients. The trace is the usual character. Fix the fundamental quaternion-to-matrix convention once in the input schema and use the exact quaternion inverse for negative edge orientation. All lower-index rows and columns below refer to (1), not to an implicit orthonormal basis. In particular a magnetic-index contraction using a Euclidean transpose in the raw orbit basis would be incorrect.

The invariant bilinear form is
\[
 C_n(i,j)=(-1)^i\binom ni\,1_{\{i+j=n\}}.
\]
Indeed it contracts each binary tensor against its unique complementary tensor through the product epsilon form. Thus \(D^n(g)^{\mathsf T}C_nD^n(g)=C_n\), and the dual representation \(D^{n,*}(g)=D^n(g^{-1})^{\mathsf T}\) obeys \(D^{n,*}(g)=C_nD^n(g)C_n^{-1}\). An inverse frame factor may be represented by a dual factor with its two external indices exchanged. No square root of a dimension or binomial norm is needed.

### 1.1. Sparse binary fusion maps

Let \(H v_i=(n-2i)v_i\), \(E v_i=(n-i+1)v_{i-1}\), \(F v_i=(i+1)v_{i+1}\), with zero outside range. In a tensor product take sums of the generators. On a dual use the negative transposes, or transform with the exact \(C_n,C_n^{-1}\) above. Write \(J=n+m-2r\), \(0\le r\le\min(n,m)\). An unnormalized highest-weight vector of the copy of \(V_J\) in \(V_n\otimes V_m\) has integer coefficients

\[
 b_J=\sum_{i=0}^r z_i v_i\otimes v_{r-i},\qquad
 z_i=(-1)^i\frac{(m-r+i)!}{(m-r)!}\frac{(n-i)!}{(n-r)!}.
\]

The recurrence \(z_{i+1}(n-i)+z_i(m-r+i+1)=0\) makes the raising derivative vanish. The columns of \(T_J\) are \((F\otimes I+I\otimes F)^k b_J/k!\), \(0\le k\le J\). They are integer: each divided power \(F^b/b!\) has a binomial coefficient in this orbit-sum basis, and the binomial expansion of the two-site divided power separates exactly. The intertwiner follows from the highest-weight construction. If \(c_J=b_J^*(N_n\otimes N_m)b_J>0\), the exact norm identity is
\[
 T_J^*(N_n\otimes N_m)T_J=c_J N_J,\qquad
 S_J=(c_J N_J)^{-1}T_J^*(N_n\otimes N_m).
\]
Thus \(S_J T_{J'}=\delta_{JJ'} I\), \(\sum_J T_JS_J=I\). A direct-dual map is obtained by the rational dual conversion, with the associated basis norms tracked through it. In the forward tensor representation
\(
 D^n(g)\otimes D^m(g)=\sum_J T_JD^J(g)S_J
\).
The central integral with coefficients \(c_j(t)\) is \(\sum_J c_J(t)T_JS_J\). The symbol \(c_J(t)\) is the central moment coefficient, distinct from the intertwiner norm \(c_J\) with no argument. Keep columns and transpose/dual maps separate in the file. Each map is sparse by magnetic weight; store as CSR with canonical row order and ordered magnetic columns. Verify both inverse identities exactly before freezing the host maps.

Multiple factors are fused on binary trees. Each intermediate path label is retained until its indicated scalar integration or summation. Never construct a dense higher-valence Casimir matrix. The direct Casimir polynomial is useful for an independent denominator argument (Section 4).

## 2. One-replica open tensor without a physical Gram

Label the original rim spins \(n_1,n_2,n_3\) on 12,13,23, and dimensions \(d_i=n_i+1\). Fix one coefficient in each output chord matrix \(D^{n_i}(Y_i^{-1})\); write \(A_i\) for the corresponding \(d_i\times d_i\) coefficient matrix. These matrices may be raw matrix units or the conjugation-basis columns of Section 3. The actual frame-dependent coefficient is obtained by replacing the three output matrices by the \(A_i\) and contracting the unchanged \(X_i=D^{n_i}(x_i)\), frame matrices, and weights. This replacement is linear in each \(A_i\).

The shared/frame variables satisfy the N41-D0 convention
\(g_1=I,\ g_2=n_2^{\rm frame}g,\ g_3=n_3^{\rm frame}g\).
Call their spin matrices \(G_i=D^{n_i}(g)\); the corresponding nonshared matrices are denoted \(N_2,N_3\) within each trace with the spin fixed by that trace. The three traces after output coefficient extraction are

\[
 \operatorname{Tr}(X_1 A_1 G_1^{-1}N_2^{-1}),\quad
 \operatorname{Tr}(X_2 A_2 G_2^{-1}N_3^{-1}),\quad
 \operatorname{Tr}(X_3 N_2 G_3 A_3 G_3^{-1}N_3^{-1}).
\]

Define local central two-factor tensors by
\[
 I_2[k,i;b,c]=\int (D^{n_1}(n_2^{-1}))_{ki}
                    (D^{n_3}(n_2))_{bc}\,k_t(dn_2),
\]
\[
 I_3[n,l;f,a]=\int (D^{n_2}(n_3^{-1}))_{nl}
                    (D^{n_3}(n_3^{-1}))_{fa}\,k_t(dn_3).
\]
Each is only a permuted \(d_id_3\)-dimensional central moment, using a dual factor for every inverse matrix. In particular all entries of each tensor, including its relative-frame sign and shared edge multiplicity, are fixed before any fixture calculation.

Put \(M_1=X_1A_1,\ M_2=X_2A_2\). Contract nonshared frames first:
\[
 L[k,c,j;b]=\sum_i I_2[k,i;b,c](M_1)_{ij},\quad
 R[n,f,m;a]=\sum_l I_3[n,l;f,a](M_2)_{lm},
\]
\[
 T[k,c,j;n,f,m]=\sum_{a,b}L[k,c,j;b](X_3)_{ab}
                                     R[n,f,m;a].
\]
These are ordinary reshaped matrix products. Their largest matrices at cap five have row and column counts at most \(d_1^2d_3,d_2^2d_3\le216\).

The remaining shared-frame product representation is \(D^{n_1,*}\otimes D^{n_2,*}\otimes D^{n_3}\otimes D^{n_3,*}\). In its explicit raw row and column index order
\[
 W[(k,n,c,f),(j,m,d,e)]=(A_3)_{de}\,T[k,c,j;n,f,m].
\]
The desired scalar coefficient equals \(\sum W_{ij} D^{\rm prod}_{ij}(g)\) times the three rim factors \(\prod_i d_i\alpha_{n_i}^2\). This is an ordinary bilinear pairing on matrix entries, not a Hermitian dot product at this stage. This explicit formula allows independent checking of the four \(g\) legs and inverse orientations.

Reorder the four factors into pairs \((n_1^*,n_3)\), \((n_2^*,n_3^*)\); apply the two binary fusion transforms to both row and column indices of \(W\). For each pair, the group matrix is block diagonal in the fused spin, so discard cross-**label** entries only after performing the exact maps. Keep every magnetic index and every pair label. With \(T_J,S_J\) as above the entry pairing transforms through \(T_J^{\mathsf T}W S_J^{\mathsf T}\). This transpose, rather than an unconjugated choice guessed from an orthonormal implementation, follows by expanding \(\sum_{ij}W_{ij}(T_JD^J S_J)_{ij}\). Next fuse the two paired irreps to total shared label \(r\le4K\). Each possible intermediate pair path contributes its own block; sum all contributions to the coefficient of \(D^r(g)\). Multiple copies of a final irrep mean the same group matrix appears several times, not that any path can be dropped.

This computes coefficients of the one-replica \(H_g(x,Y)\). Integrating a same-\(g\) two-replica moment by a direct tensor product of all eight occurrences would be much larger. Instead use the central Gram of the one-replica coefficient functions in Section 3.

## 3. Central conjugation channels and the six moments

For each group variable, the matrix-coefficient vector of \(D^r\) or \(D^r(\cdot^{-1})\) transforms under conjugation as \(V_r\otimes V_r^*\). Fuse this representation into even twice-spins \(j=0,2,\ldots,2r\), with one copy per \(j\). Let \(f_{r,j,m}\), \(0\le m\le j\), be its rational coefficient basis obtained by applying \(S_j\) to the raw vector of matrix entries; use the orbit-sum representation in the fused coordinates. The raw vector is \(\sum_j T_j f_{r,j}\). Thus in Section 2 a fixed output-basis coefficient is extracted by inserting precisely one column of \(T_j\) (after reshaping to a matrix), not by guessing an orthogonal projection in raw coordinates. Apply the same transformation to the resulting shared \(g\) coefficients.

For a central group law, the covariance Gram of these value vectors is

\[
 E\,[f_{r,j,m}\,\overline{f_{r',j',m'}}]
 =1_{\{j=j',\ m=m'\}}\,
       \frac{\gamma_j[r,r']}{N_j(m)}.                         \tag{2}
\]

Indeed invariance under conjugation annihilates the inequivalent irreps, and \(D^j N_j^{-1}(D^j)^*=N_j^{-1}\) determines the invariant covariance on a single irreducible value space. This is why the orbit-sum **inverse** norm belongs here. Extract \(\gamma_j\) from one magnetic row, then verify magnetic scaling and off-sector zeros on small cases. Compute these small multiplicity matrices by the two-representation central moment from Section 1.1 with the correct adjoints. A central mean is supported only at \(j=0\). The means are obtained by contracting \(E D^r=c_r I\) through the same rational basis transform.

For \(g\) the original \(r\) budget is \(4K\), for each \(Y_i\) it is \(K\). Hence the dense multiplicity block dimensions in (2) are at most \(4K+1\) and \(K+1\) respectively. They are not the dimension of the full common-frame tensor.

Let \(H(x;g,Y)\) denote the assembled \(H_g\). Interpret a squared norm below as the actual nonnegative norm for a probability law; it is an invariant Hermitian quadratic expression for the formal rational fixture laws. The formal central coefficients in D0 need not themselves define probability densities. The same formulas remain algebraic, without inferring positivity from them. The function is real by SU(2) character reality and real central coefficients; insist the imaginary component of each final rational moment vanishes.

* \(M=E_{g,Y}H\): contract the four central mean vectors.
* \(Z=E_g|E_YH|^2\): contract the three central \(Y\) means first, then the \(g\)-Gram of the remaining coefficient vector.
* \(U=E_Y|E_gH|^2\): contract the shared \(g\) mean first, then the three \(Y\) Gram factors. This averages independent shared frames, with independent nonshared frames already used in each one-replica coefficient.
* \(V=E_{g,Y}|H|^2\): apply all four central Gram factors to the one-replica coefficient tensor. This is the same shared \(g\) in the two replicas, not two separately averaged shared frames.
* \(U_0\) and \(V_0\) insert the common conjugation projection \(P_Y\) on the three \(Y\) variables. Because the magnetic law is central on each chord, \(P_Y\) is self-adjoint and idempotent for the Gram. Thus \(U_0=\|P_Y E_gH\|^2\) and \(V_0=E_g\|P_YH\|^2\). These are the ordinary common Haar rotation of the second replica. For a fixed triple of conjugation spins \(j_1,j_2,j_3\), their singlet is one-dimensional if the triangle and parity conditions hold, and zero otherwise. Obtain its embedding \(T_0\) by fusing the first two to \(j_3\) and then to zero with the third. Let \(N=N_{j_1}\otimes N_{j_2}\otimes N_{j_3}\), \(c_0=T_0^*NT_0\), \(S_0=T_0^*N/c_0\). If \(a\) is the coefficient column of a linear pairing \(a^{\mathsf T} f\), the projection extracts \(z=T_0^{\mathsf T}a\), then has projected coefficients \(S_0^{\mathsf T}z\). By (2), contraction in the magnetic indices contributes \(S_0N^{-1}S_0^*=1/c_0\). Retain this rational factor, together with the three multiplicity Gram blocks. Summation over magnetic triples with conserved weight is a sparse dot product; one must not separately conjugation-average the three chord factors. Conjugation multiplicity labels \(r_i\) are retained during this projection.

For clarity, the one-replica tensor in a fixed sector \((j_g,m_g,j_1,m_1,j_2,m_2,j_3,m_3)\) has up to four multiplicity axes \((r,n_1,n_2,n_3)\). Within such a sector apply the four small Gram matrices sequentially with CSR maps or dense axis maps, multiply by the tracked magnetic norm factors, then perform the final scalar pairing. With the column convention $H=a^{\mathsf T}f$ and $G=E[f\overline f^{\mathsf T}]$, that pairing is $a^{\mathsf T}G\overline a$ (apply $G$ to $\overline a$, then pair with $a^{\mathsf T}$, or apply $G^{\mathsf T}$ to $a$ and pair with its adjoint). Do not rely on $G$ being real. Intersector cross terms vanish by (2). For \(U,V_0,U_0\) additionally accumulate the central \(g\) contraction or common \(Y\)-singlet dot product before the axis contraction. In the projected moments the singlet mixes magnetic triples; finish the sum over that triple at fixed \(j_i\) and multiplicity labels before its norm, and never sum the separate magnetic squared norms. This is the contraction order needed to retain the rectangle channel.

### 3.1. Memory and expected work

At cap two and cap five,

| quantity | K=2 | K=5 |
|---|---:|---:|
| largest single rim dimension \(K+1\) | 3 | 6 |
| largest local pair dimension \((K+1)^2\) | 9 | 36 |
| raw shared-frame \(W\) entries for one fixed \(Y\)-coefficient triple | 6,561 | 1,679,616 |
| complex residue bytes for one raw \(W\) | 52,488 | 13,436,928 |
| one-replica shared coefficient-space dimension \(\sum_{r=0}^{4K}(r+1)^2\) | 285 | 3,311 |
| one chord coefficient-space dimension \(\sum_{n=0}^K(n+1)^2\) | 14 | 91 |
| three chord coefficient-space dimension | 2,744 | 753,571 |
| sector multiplicity upper bound \((4K+1)(K+1)^3\) | 243 | 4,536 |

A residue pair occupies eight bytes. Two raw \(W\) buffers at cap five occupy below 27 MB. Pair-fusing row/column maps on axes of length at most 36 and keeping only corresponding pair blocks reduces the worst paired entry count to
\[
 \left(\sum_{j=0,2,\ldots,10}(j+1)^2\right)^2=286^2=81,796
\]
for the all-maximum cap-five spins. Final shared coupling between those pair irreps has dimension at most 121. The four-axis sector contraction needs only tens of kilobytes of residue data outside the coefficient generator and maps. It is not necessary to allocate a dense physical Gram, or a square matrix in the entire eight-occurrence shared-frame space. The full unstreamed \(g,Y\) coefficient table would nevertheless be approximately \(2.50\times10^9\) complex entries at cap five, which is too large for this route. The host schedules sectors, feeds small coefficient tiles and maintains accumulated scalar residues separately per prime, moment and fixture. For the projected moments accumulate the singlet blocks one conjugation-spin triple at a time.

This is a memory bound, not a claim of affordable wall time. There are up to \((4K+1)^2(K+1)^6=20,575,296\) magnetic sector combinations at cap five, before removing impossible ones; the repeated coefficient generation can dominate. Factor extraction, hoisting of \(I_2,I_3,X_3\) and fixed frame maps, and grouped batched GEMM/CSR are essential. Cap two first measures coefficients produced per second, sector counts, nonzero map terms, memory and per-prime work. Use this to choose the cap-five fixture budget in a new registration. Do not launch the full sector product or extend a cap without this information. The proposed first production allocation is on a single available healthy GPU, one prime at a time, with a 256 MiB initial device budget for the local primitives. The host budget and runtime must also be fixed prospectively after the cap-two pilot. No laptop GPU is required.

For a direct two-corner contraction, the same open representation of both corner tensors would be joined at the common \(g\) factors before integration. In the product one-replica \(H_A H_B\), shared spin may reach \(8K\), and the common projection acts across all six \(Y\) conjugation irreps, with its full singlet multiplicities. This is a separate work packet. The separable five-moment criterion of N41 (16) only requires the single-corner contractions described above, with its directed error and uniform-domain enclosure.

## 4. Rational clearing, certified CRT range and physical coefficient error

### 4.1. Exact scalar denominator independent of fusion implementation

For a variable with total twice-spin degree \(d\) across its occurrences, let \(\mathcal J_d=\{d,d-2,\ldots\}\). On the tensor product, use the integer total Casimir
\[
 \mathcal C=H^2+2(EF+FE),
\]
whose eigenvalues are \(j(j+2)\) on \(V_j\). It is integer in the tensor product of raw orbit bases, including *dual* factors with negative transpose generators. On that representation the central integral is the rational matrix
\[
 \sum_{j\in\mathcal J_d} c_j\prod_{j'\in\mathcal J_d,\ j'\ne j}
 \frac{\mathcal C-j'(j'+2)I}{j(j+2)-j'(j'+2)} .                 \tag{3}
\]
An absent irreducible has projector zero; including all same-parity labels does not create states. Define the common integer
\[
 L_{\le D}=\operatorname{lcm}_{0\le d\le D,\ j\in\mathcal J_d}
       \prod_{j'\in\mathcal J_d,\ j'\ne j}
         |j(j+2)-j'(j'+2)| ,
\]
with empty products one. This bounds the rational denominator of (3) after clearing the central coefficient denominators. It is computable without constructing the Casimir matrices or a dense Gram.

Let \(q_i\) be a positive common coordinate denominator of each rational unit input quaternion and suppose the chosen rational central coefficient lists satisfy \(|\alpha_j|,|\beta_j|\le1\). Let \(A_\alpha=\operatorname{lcm}_{j\le8K}\operatorname{den}(\alpha_j)\) and \(A_\beta=\operatorname{lcm}_{j\le2K}\operatorname{den}(\beta_j)\). The following single clearing integer suffices for **every** one of the six scalar moments:

\[
 \mathcal Q =
 (q_1q_2q_3)^{2K}
 A_\alpha^{18}A_\beta^6
 L_{\le2K}^{10}L_{\le8K}^{2}L_{\le6K}.                         \tag{4}
\]

To justify (4), the original expression contains at most six rim coefficients \(d_n\alpha_n^2\), giving twelve of the alpha factors; at most six independent temporal frame integrations give six more. The nonshared frames are four integrations of degree at most \(2K\); the one or two shared variables have degree at most \(8K\). There are at most six independent magnetic \(Y\) variables of degree at most \(2K\), and at most one common Haar rotation of degree at most \(6K\). Each input matrix is evaluated at most twice in its rim, with degree at most \(K\). Inverse fixed inputs are quaternion conjugates and have the same denominator. For the integration variables, inverse matrices are swapped dual legs; their tensor Casimir in (3) has integer generators. This accounts for all ten \(L_{\le2K}\) factors, two \(L_{\le8K}\) and the single \(L_{\le6K}\). In particular (4) does not depend on cancellation of floating Clebsch--Gordan representatives.

During modular computation, all rational entries of fusion maps, central Gram factors, mean and singlet normalization are evaluated via modular inverses. The host must exclude primes dividing *any* intermediate denominator, including the \(c_J\) intertwiner norms, binomial norms or their dual inverses, projection factors, and every denominator in (3)--(4). Those extra denominators need not be inserted into (4), because it already clears the original exact scalar expression and the contraction is an exact algebraic identity. They still constrain the admissible primes. Build the finite denominator-factor inventory and verify every chosen prime is coprime to it before acquisition.

### 4.2. Absolute numerator bound without a huge coefficient sum

In orthonormal spin bases the fixed unit-quaternion matrices are unitary. For every temporal, magnetic or Haar independent integration, its tensor-product central operator (3) has operator norm at most one because it is a sum of orthogonal projectors multiplied by coefficients of modulus at most one. This remains true for the formal rational coefficients if not genuine probability measures. Each matrix entry of every such operator is therefore bounded by one in modulus in the orthonormal basis. We can use that basis for bounding the scalar value, independently of the rational basis used to compute it.

Each one-replica trace term has four, four and six matrix factors on the three rims after expanding \(g_2,g_3\). Across two replicas the total is 28; a rotated second replica adds two factors of the common Haar element at each rim, yielding at most 34. Expand scalar traces in magnetic indices and integrate each independent frame; this produces the central matrix entries just bounded. For any fixed six-label tuple the absolute number of index terms is at most \((K+1)^{34}\). Summing the label coefficient absolute weights yields the conservative common bound
\[
 |M_j|\le B_K=
 \left[\frac{(K+1)(K+2)}{2}\right]^6 (K+1)^{34}
 \quad\text{for every }M_j\in\{M,Z,U,V,U_0,V_0\}.              \tag{5}
\]
No sign cancellation or probabilistic interpretation of a formal coefficient list enters this bound.

Thus \(\mathcal Q M_j\) is a (real) integer with absolute value at most \(\mathcal Q B_K\). Reconstruct by signed CRT only after selecting a product of distinct primes \(P_{\rm CRT}>2\mathcal Q B_K\). Gaussian-integer modular pairs also check the imaginary residue, which must reconstruct to zero. Retain the complete prime list and the actual product bit length and margin, and the exact \(\mathcal Q,B_K\) and intermediate-denominator inventory on the host. A rational fixture output may be reduced to lowest terms only after reconstruction. A smaller practical denominator or coefficient bound may replace this conservative choice through a separate exact proof committed before a run; never infer it from observed residues.

In the next preflight the host extracts the exact rational maps and denominators, computes (4)--(5) as arbitrary-precision integers, chooses descending distinct proven primes below \(2^{31}\) avoiding the inventory, and stops only when the product criterion holds. This preflight and its frozen result must precede modular acquisition. No prime list or reconstruction claim is made here because no maps or physical rational surrogates have been generated in this packet.

### 4.3. Directed specialization to the physical Bessel coefficients

The ordinary coefficients are not rational. Choose rational surrogates inside validated intervals, of magnitude at most one, and freeze them before a modular arithmetic run. Prove \(|\alpha_j-\widetilde\alpha_j|\le\delta_\alpha,\ |\beta_j-\widetilde\beta_j|\le\delta_\beta\) on the **full required intermediate** index ranges. The central operators in orthonormal coordinates differ in norm by at most the corresponding coefficient error. Telescoping the original index contraction used in (5), retaining the same coefficient absolute bound, yields the adequate conservative error
\[
 |M_j-\widetilde M_j|\le B_K(18\delta_\alpha+6\delta_\beta)
\]
because there are at most six squared-alpha factors (sensitivity at most \(2\delta_\alpha\) each), six temporal frame averages, and six magnetic averages. Haar rotation is exact. This is an upper bound on the coefficient-specialization error for a **finite rim cutoff**, not the rim tail. The cap-five rim error from N41-C0 must still be charged separately in the unnormalized moments, with the directed signed subtraction and denominator of N41 (16) applied afterward. A tighter telescoping using local \(L^2\) bounds is possible but not assumed. The host must certify that the chosen rational precision makes the conservative charge useful before launching the larger contraction.

The modular computation itself is at rational fixtures or rationally specified physical approximants. It does not provide a global enclosure over all input quaternions. A uniform sign still requires a separately registered invariant-domain cover or an exact coefficient-polynomial enclosure.

## 5. Primitive and independently generated validation

The draft CUDA C++ source is
`ledger/evidence/YM-N41D1/modular_contract.cu`.
It follows the row-major device-buffer and explicit shape convention of R428c's `contract.cu` but uses no floating GEMM. It supplies a 16x16 shared-memory tiled complex modular matrix product with transpose/adjoint flags, and a generic CSR map applied to a selected tensor axis in layout \([outer,axis,inner]\). Every output is written by exactly one thread, accumulation order is fixed, each product is reduced modulo \(p<2^{31}\) in uint64, and the canonical pair layout represents \(\mathbb Z[i]/p\) by two uint32 components. No assumption that \(-1\) has a square root modulo \(p\) is necessary. The one-shot C ABI validates prime, lengths, pointers, input residues and CSR intervals, and accepts an explicit device-byte limit. A production driver should keep resident device tiles and invoke those same kernels without repeated host copies. The source is uncompiled and unexecuted.

Prospective compile:
\[
 \texttt{nvcc -O3 -std=c++17 -arch=sm\_86 -shared -Xcompiler -fPIC}
\]
with `modular_contract.cu` as source and an external output library. The GPU, build compiler, source hash, exact prime list and input table, wall and address-space caps, and independent reader freeze must all be recorded before running. No GPU claim is made now.

### 5.1. Small primitive controls (new exact fixtures)

Use canonical residues of the following Gaussian-integer matrices, first at \(p=101\) and then \(p=2147483647\) (prove primality in the frozen preflight):

\[
 A=\begin{pmatrix}1+2i&3-i\\ i&-2+4i\end{pmatrix},\qquad
 B=\begin{pmatrix}2-i&-1\\5+3i&2+2i\end{pmatrix},\qquad
 AB=\begin{pmatrix}22+7i&7+2i\\-21+16i&-12+3i\end{pmatrix}.
\]

Check all transpose and conjugation flag combinations against a fresh direct host complex-modular loop. Also set \(m=19,n=23,k=17\) to force partial tiles; let row-major input entries be \(a_{ij}=(3i-5j-7)+i_{\rm imag}(ij-2)\), \(b_{ij}=(2i+5j+1)+i_{\rm imag}(i-3j)\), where \(i,j\) are zero-based indices and \(i_{\rm imag}\) denotes the imaginary unit. The independent reference loops over the exact signed Gaussian integers then reduces modulo each prime. Require complete equality of every element, including transposed storage shapes compiled from the same mathematical operands.

CSR axis map with \(outer=2,source=3,target=2,inner=2\):
\[
 L=\begin{pmatrix}1&-2i&0\\0&3+i&4\end{pmatrix}.
\]
Use input batch matrices
\[
 X_0=\begin{pmatrix}1+i&2-i\\3&-1+2i\\4-i&-2\end{pmatrix},\quad
 X_1=\begin{pmatrix}-3+i&0\\2+i&5\\1-i&-4+2i\end{pmatrix}.
\]
The direct products are
\[
 LX_0=\begin{pmatrix}1-5i&6+i\\25-i&-13+5i\end{pmatrix},\quad
 LX_1=\begin{pmatrix}-1-3i&-10i\\9+i&-1+13i\end{pmatrix}.
\]
Test zero-nonzero-count row, multiple batches and both primes. Deliberately invalid residue \(p\), malformed CSR row offset, out-of-bounds column, composite modulus, insufficient cap and overflowing size must be rejected by the ABI. Test Gaussian-integer negative signs through signed CRT reconstructed with a product larger than twice the known numerator envelope. None of these fixtures uses the earlier D0 cap-one outputs.

### 5.2. Independent mathematical controls before cap-five

Use independently generated data from the frozen D0 registration, not the primary cap-one tables.

* At \(K=2\) and at \(K=5\) in one-rim tests, use exact formal alpha and beta assignments specified by D0. For Haar magnetic law compare \(M=Z=1\) and the four closed one-rim sums from D0 Section 3 at flat and noncentral rational \(x\). In particular \(V_0\)'s upper intermediate channel reaches \(2K\). At flat \(K=2\), removing that label deletes the strictly positive term \(\alpha_2^6\alpha_4 d_4\) in the \(n=2\) summand. It must fail. At cap five likewise test the label \(10\), independent of cap-one data.
* For non-Haar formal magnetic coefficients at \(K=2\), independently expand the one-rim character products in quaternions and integrate with D0's sphere-direction and scalar moment formulas. Compare all six exact moments at flat, axial, and a rational quaternion. Verify simultaneous conjugation equality. No positivity of formal coefficients is required in the decision.
* For two active rims at \(K=2\) use Haar magnetic law and the complete theta sum for \(U_0\) in D0 at flat and the crossed inputs. Obtain the theta feature from an independently generated spin-network contraction using N38e's raw norm or the exact relative-frame projector, with \(J\) reaching four. No restriction to physical path cap two is permitted. A separate-rim conjugation projection must fail a noncentral paired control.
* For the full active triangle choose at least one flat and one noncentral rational fixture at \(K=2\), with Haar and formal magnetic coefficients. Independent reader uses a distinct Cartesian relative-moment integration on the declared small fixtures, or exact full linked spin-network Gram sufficient to reproduce the same moments. Its source is frozen first, and it must preserve the independent nonshared frames and common \(g,r\) index distinctions. The full triangle must pass all six moments, all exact prime residues or signed reconstructed fractions, and the projection mutation at a relative-sensitive input. If this independent validation cannot fit the prospective cap, report it unresolved and redesign; do not silently omit the full triangle and start cap five.

The host preflight separately verifies orbit-sum matrix representation multiplication and inverse, \(S_J T_{J'}\) and complete fusion resolution, Schur scaling (2) for magnetic Gram blocks, and all allowed shared intermediate channels. The exact denominator and CRT-bound inventory is computed before execution. Both actual kernel source and independent fixtures must be frozen. All decisions use exact equality, not a floating tolerance.

Only after the cap-two controls and throughput measurements have been reviewed is a new capped cap-five moment run appropriate. The full-rim signed error allowance, uniform input-domain enclosure, and actual five-moment target remain independent mathematical obligations. No finite-fixture pass would establish a connected Wilson comparison, let alone a continuum gap.

## 6. Bounded V0 primitive result

The prospective V0 fixture validation was separately registered, independently frozen, and executed once on the desktop RTX 3060. The complete independent reference and GPU output match byte for byte on all 14,959 data rows, including 14,942 modular pairs, four signed CRT pairs, and thirteen rejection/status rows. A local-model-assisted dot adapter separately matches every valid residue/CRT key. See `ledger/evidence/YM-N41D1/validation-result.md` and the sealed raw synthetic CSV there. The cap-two coefficient generator and streamed six-moment tensor harness have not been exercised by this validation.
