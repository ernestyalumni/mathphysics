# N41 E2. Resident modular consumer of the E1 cap-two tensors

**Design and draft source, not compiled or run.** This packet follows the V0 verified modular primitive (bfa4fb629) and the V1 representative matrix-shape test (072cdb6f1). It is distinct from the E0 recoupling and E1/D0d coefficient generator. E0 at 56280ab03 uses the averaged symmetric-power basis and its rational dual; the E1 author confirmed the module boundary below. No physical moment table or independent CPU H-generation result is assumed here.

## 1. Host-to-device ABI and basis

The E1 exporter owns exact recoupling, orientation, source electric factors, local central moments and the common-color projection. This GPU consumer takes already generated coefficients of \(H_g(x,Y)\) and \(P_Y H_g(x,Y)\), plus their exact local bilinear Gram and mean factors. It must not regenerate H by reading or adjusting a previous reducer's outputs.

Use E0's **averaged** symmetric-power basis \(v_i^{\rm av}=v_i^{\rm sum}/\binom ni\), with metric \(\operatorname{diag}(1/\binom ni)\). If a sum-basis map from the earlier N41D1 derivation is used, the exact basis change is \(D^{\rm av}=B_n D^{\rm sum} B_n^{-1}\) where \(B_n=\operatorname{diag}\binom ni\). Do not use sum-basis Gram metrics in this interface. All H coefficients are in the forward matrix-entry function basis \(D^n_{ij}(Y)\), with any inverse entries converted by the host's exact E0 orientation map. For each ordinary axis the index order is lexicographic \(n,i,j\), \(i,j=0,\ldots,n\). At \(K=2\), use the full one-chord basis of size 14 and the full shared basis through \(r=8\) of size 285, including explicit logical zeros for inactive sectors. The tensor \(H[a,b,c,d]\) is row-major with axes \(Y_{12},Y_{13},Y_{23},g\), so \(d\) is the fastest index.

All three chord variables share one magnetic Gram \(W_y\) and mean row \(m_y\). The shared-frame Gram \(G\) and mean \(m_g\) use the temporal central law. They are the exact **bilinear** forms \(E f_i f_j\), not Hermitian forms. The real kernel values in the ordinary moments are equal to their conjugates, but the individual coefficient functions may be complex. This consumer therefore does not insert conjugation of the coefficients in any dot product.

The projected coefficient table \(PH[\nu,d]\) has the compact invariant output label
\(\nu=(n_1,n_2,n_3,R_1,R_2,R_3)\), in lexicographic order, with \(R_i\in\{0,2,\ldots,2n_i\}\) and admissible triangle. The shared index \(d\) is again fastest. In E1's agreed convention, put \(t_i=(-1)^i\binom ni\) and use its exact dual-intertwiner expression
\[
 f^n_{R,B}(Y)=\sum_{a,b} B_R[B,(a,n-b)]\,t_b D^n_{ab}(Y).
\]
The inverse is \(D^n_{ij}(Y)=t_j^{-1}\sum_{R,A}C_R[(i,n-j),A]f^n_{R,A}(Y)\). Here \(C_R,B_R\) are the exact E0 intertwiner and dual, respectively. For an admissible triple of colors the common singlet column is
\[
 I_A=\sum_p C^{R_1,R_2}_{R_3}[(A_1,A_2),p]\,
              C^{R_3,R_3}_0[(p,A_3),0],
 \qquad J_B=I_B G_{\mathrm{prod}}(B)/\|I\|^2
\]
with the E0 averaged-basis metric and its exact bilinear singlet dual. If the transformed coefficient row is \(h_A\), the projected coefficient is \(\sum_A h_A I_A\), and its compact basis function is \(F_\nu=\sum_B J_B\prod_i f^{n_i}_{R_i,B_i}(Y_i)\). The host generator must produce that projected coefficient table and the corresponding compact bilinear Gram \(W_0[\nu,\nu']=E F_\nu F_{\nu'}\). It must not substitute a raw Euclidean singlet norm or separately average the individual rims. The consumer does not independently prove the projection; that is a separate E1 exact validation.

### Exact interchange schema proposed for E1

For each fixture and coefficient regime, maintain one immutable manifest with:

- Basis identifier N41-E0-averaged-sym-forward, pairing bilinear, rim cap, input key and shared maximum degree; axis sizes and order, the ordered projected label list, and the expected output order \(M,Z,U,V,U_0,V_0\).
- Exact rational sparse arrays H, PH, and five local maps Wy, G, W0, my, mg; each nonzero Gaussian rational entry has signed real/imaginary numerators and positive denominators, reduced, with row-major flat index (H or PH) or (row,column) (maps). Missing entries are exact zeros. Forbid repeated keys, retain all allowed labels even if the actual coefficient vanishes.
- A host-derived common scalar clearing integer, the exact bound and prime inventory described in Section 4, and file hashes, independently frozen before acquisition.

The five maps have shapes \(y\times y,\ g\times g,\ P\times P,\ 1\times y,\ 1\times g\). They are converted to canonical CSR, with sorted distinct columns and no nonfinite or approximate data. Build canonical real/imaginary uint32 residues by rational modular inversion for each selected prime. A packed fixture may store row-major little-endian residue arrays; CSR offsets are uint64 little-endian, column indices uint32 little-endian, value arrays complex residue pairs. Only one fixture and prime is consumed at a time. Preserve the exact rational source separately from modular packed arrays. Do not infer rational denominators by observing CRT outputs.

The specific resident C ABI in axis_moments.cu is

    n41_axis_moments(
        uint32 p, size_t y, size_t g, size_t projected,
        const Residue* H, const Residue* PH,
        const HostMap* Wy, const HostMap* G, const HostMap* W0,
        const HostMap* my, const HostMap* mg,
        Residue* out6, size_t device_byte_cap)

with POD layout

    Residue { uint32 re, im; }
    HostMap {
        size_t source, target, nnz;
        const uint64* row_ptr;  // target + 1
        const uint32* column;   // nnz
        const Residue* value;  // nnz
    }

Inputs are host arrays. Every pointer stays valid during the call. Null column/value pointers are allowed only at nnz=0. All dimensions must match and all residues must be canonical. A successful output is six residues in order \(M,Z,U,V,U_0,V_0\); return zero on success, two on invalid arguments, one on device error. A nonzero status makes the entire fixture unresolved. The host packer must check sorted unique sparsity keys, exact input dimensions, and denominator inventories as specified above. No acquisition from a partial manifest.

## 2. Resident contraction schedule

The source includes the V0 primitive unchanged. The consumer allocates \(H\) and \(PH\) once, uploads each of the five maps once, and keeps all operations for a fixture/prime on one device. It uses two alternating work buffers for CSR axis applications. Applying a map to axis \(j\) uses the lexicographic reshape into \([outer,source,inner]\), with \(outer\) the product of preceding dimensions and \(inner\) the product of following dimensions. Means are one-row CSR maps, not a dense reduction over all four axes.

Let \(h_g=(m_y\otimes m_y\otimes m_y)H\), a length-\(g\) coefficient vector, and \(h_Y=Hm_g^{\mathsf T}\), a length-\(y^3\) coefficient vector. Similarly \(h_P=PHm_g^{\mathsf T}\). All transposes below are algebraic, not adjoints.

1. Apply \(m_y\) successively to axes 0,1,2 of \(H\); preserve the resulting \(h_g\). Apply \(m_g\) for \(M\), then \(G\) to the same saved \(h_g\) and take a bilinear dot for \(Z=h_g^{\mathsf T}Gh_g\).
2. Apply \(m_g\) on axis 3 of the original \(H\) to obtain and preserve \(h_Y\). Apply \(W_y\) successively to axes 0,1,2 and dot with \(h_Y\), giving \(U=h_Y^{\mathsf T}W_y^{\otimes3}h_Y\).
3. From the original \(H\), apply \(W_y\) on all three chord axes and \(G\) on the last axis. Dot with the original tensor, giving \(V\). This uses the shared frame in both replicas.
4. Apply \(m_g\) to axis 1 of \(PH\), preserve \(h_P\), apply \(W_0\) to axis 0 and dot, yielding \(U_0\).
5. Apply \(W_0,G\) to the original \(PH\), then take the bilinear dot, yielding \(V_0\).

Each dot partitions the input into fixed contiguous 4,096-entry intervals. A block of 256 threads accumulates canonical modular products on its own interval and uses a fixed shared-memory binary reduction. One partial per block returns to the host and is summed in order modulo the prime. No floating arithmetic, atomic accumulation or cancellation-dependent pruning. In particular do not reuse the V0 square GEMM for the final rank-one dot, which would waste nearly all threads.

For the cap-two full ordinary tensor \(14^3\cdot285=782040\), one complex residue buffer occupies 6,256,320 bytes. With projected axis dimension \(P\le216\) the projected source occupies at most 492,480 bytes. The maximum explicit consumer allocation bound at this cap is

| Allocation | Bound in bytes |
|---|---:|
| H and PH | 6,748,800 |
| two work buffers at largest tensor size | 12,512,640 |
| saved mean buffer (max \(14^3,285,216\)) | 21,952 |
| dot partials (191 complex entries) | 1,528 |
| Wy, G, W0, my, mg CSR (even if dense) | 1,544,688 |
| total explicit device bytes | 20,829,608 |

The map bound is conservative: e.g. a dense \(285\times285\) map has 81,225 complex entries and corresponding uint32 columns plus 286 uint64 offsets, below 977 kB. Actual magnetic selection rules make many entries zero. The cap is calculated exactly from the supplied map dimensions and nnz before allocating. The reference/source export and modular CPU packing are separate host costs. For cap five, a single full dense H would be impractical; the sector- and label-tiled plan of N41D1 is still needed. The current ABI deliberately consumes the cap-two full coefficient array, not a cap-five allocation.

For a square map on an unchanged axis the exact arithmetic count is \(outer\cdot inner\cdot nnz\) complex residue products. In particular the V path's three Y maps cost \(3y^2g\,nnz(W_y)\), and G costs \(y^3 nnz(G)\). This is a prospective operation count, not a measured runtime. Record actual nnz and timing per fixture and prime before considering cap three. The complex modular arithmetic is the same verified V0/V1 primitive; the new dot and resident sequence themselves require independent tests.

## 3. Prospective separate consumer validation

Before taking a physical E1 export, freeze a synthetic exact-input validation plan and an independent reducer. The source currently contains no fixture execution/harness. Two useful controls are:

- A fully enumerated toy with \(y=2,g=3,P=2\), all arrays Gaussian-rational and fixed. Give H and PH distinct entries with nonzero imaginary parts, symmetric Gram matrices with nontrivial off-diagonal entries, and nonconstant mean vectors. The independent reference directly enumerates all indices in each of the six displayed expressions. In this fixture PH is a declared independent input, not a claimed projection of H. Complex results are legitimate and will detect a wrong conjugation.
- A representative cap-two axis-size synthetic fixture, with \(H\) formed as a sum of two separable four-axis Gaussian-rational vectors, and PH as a distinct sum of two separable two-axis vectors. Fix nontrivial sparse symmetric tridiagonal or block-tridiagonal maps including some exact zeros, and separate mean rows. Independent reference uses the factorization into a finite set of local scalar bilinear products (two terms per mean, four per norm), not the GPU's full-array axis contraction. Choose prime list and denominator bound before output. The detailed arrays, keys, expected output schema, runtime budget, and negative ABI controls belong to that registration, and are not authorized by this design alone.

Only after both consumer controls agree exactly should E1b supply the actual cap-two one/two-rim coefficient tensors and complete theta checks, followed by the predeclared at most three full-triangle fixtures if the CPU exporter and independent reader fit their budgets. A GPU consumer replay against a different CPU contraction of the *same* exact H and PH checks the axis stage. It does not independently validate the generation of H or the common singlet projection; those require the E1 independent representations and controls, including the crossed input and missing shared-channel mutation. The verified V0/V1 tests do not replace either check.

## 4. Clearing and absolute bound for the interchange consumer

For arbitrary rational input arrays, including synthetic tests that are not actual spin kernels, define \(D(X)\) as the lcm of the denominators of all real/imaginary coefficients in \(X\), with \(D(0)=1\). A valid shared integer clearing for the six raw scalars is the lcm of the following six divisibility bounds:

\[
\begin{array}{c|l}
 M & D(H)D(m_y)^3D(m_g)\\
 Z & [D(H)D(m_y)^3]^2D(G)\\
 U & [D(H)D(m_g)]^2D(W_y)^3\\
 V & D(H)^2D(W_y)^3D(G)\\
 U_0 &[D(PH)D(m_g)]^2D(W_0)\\
 V_0 &D(PH)^2D(W_0)D(G).
\end{array}
\]
This follows by expanding the finite bilinear expressions or charging each exact map application. For an actual physical spin H export, Section 4 of N41D1 provides another exact denominator bound by the original Casimir integrals. A gcd of two proved common multiples is still a valid clearing, if the exact physical H and projection identities have themselves been verified. Do not assume the physical denominator formula for arbitrary synthetic matrices.

Write \(L(X)=\sum_i (|\Re X_i|+|\Im X_i|)\), \(m=\max_i(|\Re (m_y)_i|+|\Im (m_y)_i|)\), \(g_m=\max_i(|\Re(m_g)_i|+|\Im(m_g)_i|)\), and \(C(A)=\max_j \sum_i(|\Re A_{ij}|+|\Im A_{ij}|)\), all exact rational nonnegative numbers. The absolute complex component-sum bounds on the six scalars respectively are

\[
 L(H)m^3g_m,\quad [L(H)m^3]^2 C(G),\quad
 [L(H)g_m]^2 C(W_y)^3,\quad L(H)^2 C(W_y)^3C(G),
\]
\[
 [L(PH)g_m]^2 C(W_0),\qquad L(PH)^2 C(W_0)C(G).
\]
They follow from submultiplicative column-sum norms for each axis and \(|a^{\mathsf T}b|_1\le L(a)L(b)\). The host can choose independently proved sharper bounds. Multiply the maximum by the common integer clearing, take its ceiling \(B\), and freeze a product of distinct primes greater than \(2B\) excluding all input and intermediate denominator factors. This guarantees unique signed CRT recovery of each real and imaginary numerator. For exact physical coefficients also retain the explicit physical-rational coefficient and omitted-rim charges before forming signed row-variance inequalities. No CRT prime-count estimate or arithmetic result is made here.

For the physical equal-coupling series at beta=11949/5000 and K<=5, the proposed signed-density perturbation estimate in 6bd6d5b32 (source review pending) uses lower-grid Bessel approximants with coefficient error at most 2e-20. Its uniform raw six-moment charge is below 2e-14 for a single corner and below 2e-11 for a directly joined two-corner moment: character orthogonality bounds the L1 perturbation of the truncated-coefficient law by delta times the square root of the sum of the representation dimensions squared, while the rim polynomial has uniform supremum below 5/2. This conditional refinement is independent of the actual ancestor and avoids charging every recoupling index term. It does not relax the exact integer clearing for the chosen rational input, and the omitted-rim C0 error, signed normalization, and domain cover still require separate certified charges.

## 5. Next registration

The draft axis_moments.cu includes the verified V0 source unchanged into its translation unit, adding a deterministic modular bilinear dot and a resident axis sequence. It has not been compiled. The next source freeze must include the exact manifest packer, the concrete synthetic fixtures, independent rational or modular reader, compile command, all resource limits and comparison schema, before any run. E1's CPU export and D0d chart work can proceed independently; this interface waits for the exact coefficient-generation input when it becomes available. Passing the synthetic consumer controls does not by itself supply any N41 moment or induced-law gate.
