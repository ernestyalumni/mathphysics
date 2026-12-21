# YM-N41F7 — factorized reduced color product-to-invariant map

## Purpose

The independently verified total-center reconstruction F4r (225b9d7e5) represents the five all-ancestor quadratic moments using same-total-color matrices at only the zero magnetic weight. F4 formula (5) then projects the weighted center products into the target invariant Fourier basis. At cap two there are 96,068 logical reduced pair inputs and 1359 invariant output coefficients. Expanding each center product into all original ancestor matrix-entry pairs would repeat costly local and color recoupling. The exact factorization below uses reduced local color product coefficients and a color-only network factor, each computed and cached independently of the physical H matrices. It does not require a dense input-to-output conversion matrix.

Use the established E0 averaged symmetric-power metric, F1 complete invariant Fourier basis, E1 local color-forward/dual, and the exact F4 total-center value basis. In this note all representation labels n,j and color labels r,s,c,R,ell are **twice-spins**; conjugation color labels are even. No physical contraction or numerical validation is claimed here.

## 1. Local reduced color product

The exact local functions \(f^n_{r,A}(x)\), \(r=0,2,\ldots,2n\), transform as a column in \(V_{r/2}\) under conjugation. The vector of pair products \(f^n_{r,A}(x)f^m_{s,B}(x)\), indexed by (A,B), thus transforms in \(V_{r/2}\otimes V_{s/2}\). The original spin-matrix product rule restricts its scalar functions to original Fourier spins j from \(|n-m|\) to \(n+m\) in steps of two. Within each original j, its color c occurs once and satisfies \(0\le c\le2j\) and even parity. For each fixed (j,c), Schur's lemma and the multiplicity-free product \(V_{r/2}\otimes V_{s/2}\) show that its coefficient map is proportional to the E0 embedding column. Explicitly
\[
 f^n_{r,A} f^m_{s,B}
   =\sum_{\substack{j\in{\rm channels}(n,m)\\
                    c\in{\rm channels}(r,s),\ c\le2j}}
     \Lambda_{n,r;m,s}^{j,c}\,
       \sum_{C=0}^{c} C^{r,s}_c[(A,B),C]\, f^{j}_{c,C}.       \tag{1}
\]
The constant \(\Lambda\) can be zero. The occurrence of many original j with the same c causes no ambiguity: project to the individual original Fourier j subspace first. The unique intertwiner from its color c value column into the product value column is the displayed **embedding**, not its metric dual. The metric dual is used when expanding the local f functions into original spin matrix entries.

An exact evaluation of \(\Lambda\) needs one nonzero embedding component. Choose C=0 and one nonzero row (A,B) of the exact E0 highest column \(C^{r,s}_c[\cdot,0]\). Expand both f functions into their original entries by E1 color_inverse, multiply using the E0 rational product rule, then use E1 color_forward on each resulting original j entry. Divide the coefficient of \(f^j_{c,0}\) by that chosen nonzero embedding component. Equivariance proves it is the same proportionality for all weights, including any coefficients vanishing by selection. A strong independent finite control is to verify (1) against the complete direct local product table for every pair of magnetic entries and all output keys at each registered cap. There are only \((\sum_{n=0}^K(n+1)^2)^2\) such input pairs of local color functions, e.g. 25 at K=1 and 196 at K=2. These are purely polynomial representation identities, independent of the Wilson coefficient table and of H.

## 2. Total-center coupling and direct invariant product map

A total-center ancestor label \(\mu=(n_1,n_2,n_3,r_1,r_2,r_3,\ell,R,R/2)\) specifies a value basis function
\[
 X_{\mu}(x)=\sum_{\mathbf A}D^{\mathbf r,\ell,R}_{\mathbf A}
              \prod_{i=1}^3 f^{n_i}_{r_i,A_i}(x_i),           \tag{2}
\]
where the exact metric dual of the two-stage coupling supplies
\[
 D^{\mathbf r,\ell,R}_{\mathbf A}
  =\sum_P B^{\ell,r_3}_R[R/2,(P,A_3)]\,
                 B^{r_1,r_2}_{\ell}[P,(A_1,A_2)].
\]
The original spins n do not enter D. The intermediate position P is fixed by the magnetic weights when admissible. For a second label \(\nu=(m_1,m_2,m_3,s_1,s_2,s_3,\ell',R,R/2)\) of the same total color R, F4 formula (5) associates the reduced pair coefficient with \((R+1)\) times the invariant Haar projection of \(X_\mu X_\nu\). No other magnetic pair enters.

The target invariant Fourier output key consists of three original degrees \(\mathbf j\) and an admissible color triangle \(\mathbf c=(c_1,c_2,c_3)\). Its scalar coefficient is extracted by the fixed E1 singlet column \(I^{\mathbf c}_{\mathbf C}\) of the three local output colors. Inserting (1) into the product of (2) for the two total-center values, then extracting precisely that singlet, gives

\[
 S_{\mu,\nu\to(\mathbf j,\mathbf c)}
  =(R+1) \left(\prod_{i=1}^3\Lambda_{n_i,r_i;m_i,s_i}^{j_i,c_i}\right)
        \mathcal N(\mathbf r,\ell,\mathbf s,\ell',R;\mathbf c),        \tag{3}
\]
\[
 \mathcal N=\sum_{\mathbf A,\mathbf B,\mathbf C}
      D^{\mathbf r,\ell,R}_{\mathbf A}D^{\mathbf s,\ell',R}_{\mathbf B}
      \left(\prod_i C^{r_i,s_i}_{c_i}[(A_i,B_i),C_i]\right)
      I^{\mathbf c}_{\mathbf C}.                              \tag{4}
\]
All quantities in (3)–(4) are exact rationals. The maps are bilinear. At each site \(C_i=A_i+B_i-(r_i+s_i-c_i)/2\) is fixed by weights; if not in \([0,c_i]\), that term vanishes. The admissibility and singlet rule also remove forbidden target triangles. The factor \(R+1\) is the dimension of the common total color in twice-spin notation, paid once for the direct center projection. The \(\mathcal N\) network contains both original intermediate paths ell and ell', the two local color triples and their common total R; it contains no original spin n or m and no target original spin j. Thus the same rational \(\mathcal N\) can be cached across all original spin choices. Each \(\Lambda\) is a local product coefficient cached independently. An entire row of the sparse map is generated by enumerating only the allowed nonzero \(\Lambda\) choices at its three local sites and multiplying by the cached network. No raw ancestor matrix-pair expansion is needed for production.

The scalar linear M uses total R=0. For each such key the triangular coupling forces \(\ell=r_3\), and its center value is exactly the existing target invariant function \(F_{\mathbf n,\mathbf r}\). In fact the embedding of the full singlet is the composition of the two E0 embeddings, and its metric dual is the composition of the two E0 duals. To see this, \(C_\ell^{*}G C_\ell=s_\ell G_\ell\) and the second embedding has its own scalar norm factor; in the dual composition both scalar factors multiply, giving the dual of the full composed embedding. This is the E1 normalized singlet dual, not an arbitrary scale. Hence the reduced linear mean entries are already the corresponding invariant Fourier coefficients, with zeros for the forbidden higher-degree keys. Verify this exact linear identification against the cap-one old map as a separate control.

## 3. Exact independent control and production implications

A sparse cap-one map can be constructed without any physical H acquisition. For all 731 logical reduced same-color center pairs, compare each full sparse invariant Fourier output column from (3) against the independent older method: expand both total-center functions through the exact E0 metric dual into the original ancestor spin entries, multiply corresponding entries, transform each product via the original spin pair maps and E1 color-forward, extract the triplet singlet, and multiply by R+1. The older source is already used by the verified F4r direct projector. This is an exact all-map control, stronger than agreement only after numerical contractions. In addition apply the factored map to the sealed F4r cap-one reduced pair/mean tables without physical H generation, and compare the complete 594 Fourier fields to the independently verified F2 result. A later cap-two map capacity pilot can separately record actual sparse count, cache support, denominator inventory, disk and runtime. Do not infer its feasibility from the cap-one test or form a dense 96068×1359 table.

The physical pair stage can use the sparse map in modular arithmetic to accumulate the Fourier output coefficients per prime directly from its reduced same-color pair matrix tiles, rather than reconstruct every reduced pair as a huge rational. Its exact denominator/preflight must include all local \(\Lambda\), color-network and singlet normalization denominators actually used. Bounds on final invariant Fourier coefficients come from their orthogonality and exact Haar norm in N41F, not from an unjustified bound on chart monomial coefficients. The optional intermediate pair CRT reconstruction and full independent physical moment reference remain separate controls.

No higher-spin physical pair calculation, uniform row sign or continuum proof is implied. The proposed algebra reduces a major potential conversion bottleneck in the direct all-ancestor route and must be independently checked before use.
