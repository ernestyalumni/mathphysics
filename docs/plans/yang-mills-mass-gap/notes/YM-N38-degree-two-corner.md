# YM-N38. The degree-two positive transfer on a three-face SU(2) corner

## Result

The positive temporal Taylor kernel of degree two on N35B's corner has rank 47 for every positive temporal coupling. Seven of these states (the constant and spin-half and spin-one characters on each of three faces) give a directly integrable interacting principal Gram. All 47 states have an explicit normalized tensor, a local fusion rule for their weighted Gram, and a degree-six positive cubature when the spatial half-weight has degree one. A uniform electric kernel envelope also gives a sufficient all-functions, all-pin angle test, including a separate test on the exact Wilson bridge.

## Labels

Paper derivations and finite exact arithmetic controls. Independent review pending. The volume and graph are fixed throughout. Time is an ordinary finite ring. The angle concerns the one-step ancestor comparison of N35C.

## Evidence

Use the edge order and tree of N35B's registration, the positive kernel of N35C (1), and the relative-Gram error conventions of N36b (1). All three dependencies are at mathphysics@365c97ce9, under the Yang–Mills plan. The spatial graph consists of three squares meeting at a corner. Contract each bivalent vertex to a single path. This produces a complete graph on four vertices with three radial edges of path length one and three outer edges of path length two.

### Physical rank and normalization

Write chi_n for the character of twice-spin n and tau=chi_1/2. In p2(b(1+tau)), chi_1^2=1+chi_2. The trivial Haar mass per edge is z=1+b+5b²/8. After division by z the convolution eigenvalues are

    a_0=1,  a_1=(b+b²)/(4z),  a_2=b²/(24z).

The factors 2 and 3 from Schur orthogonality are included. At each bivalent vertex the two labels coincide. On the reduced graph the allowed triples obey the triangle inequalities and have even sum, with one invariant each. The edges labeled 1 therefore form an even subgraph. If this subgraph is empty, the edges labeled 2 can be empty, a triangle, a square, a five-edge subgraph or the entire graph (1+4+3+6+1). If it is a triangle, the other three edges meet its fourth vertex and carry either zero, two, or three labels 2 (4 times 5). For a square either diagonal may have label 2 (3 times 4). The total is 47. The empty labeling alone has positive electric eigenvalue at b=0. At b>0 the trace of the electric pth power is the sum of C_s^p, with C_s the product of the nine original link eigenvalues. Use two factors for each outer edge.

For an explicit basis orient the six paths. For each oriented path take the matrix of its group product in spin n/2, multiplied by sqrt(n+1). At each vertex contract its three indices with the unique unit singlet, identifying a dual magnetic index m with (-1)^(j-m) times the index -m in spin j. These are the normalized Wigner 3j tensors in a fixed ordering of incident paths. Equivalently use the invariant vector at the source legs and its dual as appropriate. Matrix orientations must be consistent across a path. Product Haar on the original links induces independent path Haar before tree fixing. Integrating a matrix against its conjugate on each path eliminates the factors sqrt(n+1) in the inner product by Schur orthogonality, leaving the product of squared singlet norms. Distinct labelings differ on a path and have zero inner product. Gauge invariance makes the tree-gauge calculation equivalent. Residual common conjugation at the root leaves all features invariant. The physical D is the sum of C_s f_s(x) conjugate(f_s(y)); hDh has the same positive rank since h is strictly positive. Its nonzero spectral moments are Tr((C S)^p), S_{st}=integral conjugate(f_s)h²f_t.

### Magnetic Gram and reciprocal denominators

Take h=product(A+B tau(q)) on the three independent outer chord matrices (or their inverses), A=1+b_s/2, B=b_s/2. Unit radial matrices contract tree indices. Write h_one²=sum c_j chi_j, with (c0,c1,c2)=(A²+B²/4,AB,B²/4). The complete local tensor for a pair of chord matrices of spins j,l is the integral of D^j_mn conjugate(D^l_pq) h_one². It equals

    (-1)^(p-q) sum_{J} c_{2J}/(2J+1)
        CG(j,m;l,-p|J,m-p) CG(j,n;l,-q|J,n-q) 1_{m-p=n-q}.

Use real Condon–Shortley coefficients and zero for c_n outside 0,1,2. This follows by decomposing the product and integrating each resulting matrix against the central polynomial. It specifies every entry by three small chord tensors and the fixed vertex contractions. In particular I <= S <= (A+B)^6 I since A-B=1. For the single-face character submatrix the local entries simplify to sum c_k over k=|n-m|, |n-m|+2,...,n+m. Products of three such local entries give every one of its 49 entries. This is an interacting sector check, not an invariant-subspace assertion.

A second method integrates each chord on the 48 nodes formed by the eight signed axes, the sixteen half-coordinate points, and the twenty-four points with two signed coordinates of magnitude 1/sqrt(2). Weight all nodes equally. Reflection kills odd exponents. For degree six the representatives x1^6, x1^4 x2², x1² x2² x3² give 5/64, 1/64, 1/192 respectively, the Haar values; degrees two and four give 1/4, 1/8, 1/24 for the even types. A spin-one matrix is quadratic in fundamental coordinates, so a feature pair times h² is at most degree six per chord. N35D's old rule gives 3/32 at x1^6. The new product rule requires 110592 chord triples and 1128 upper-triangular entries. Its local arithmetic may use the real algebraic numbers in nodes and singlets. The Gram implementation below exercises the principal submatrix; the full 47 by 47 contraction is specified above.

For the normalized N35C pencil set v=h f and A_l=C(SC)^(l-1). F=T_t(b0,y), H_j=T_(P-t+j)(x,b0) and the scalar Z=T_P(b0,b0) are the actual pin-normalizing denominators. Ratios R/F and a_j/H_j in N35C (6) cancel the same endpoint h, so each reduced variable denominator is a linear combination of undressed features of coordinate degree at most two per chord. Its positivity follows from the original temporal polynomial. For a relative reciprocal polynomial of degree n-1 the reduced numerator ratio times v v* has degree at most 2+2(n-1)+6=2n+6 per chord. Use N35C's higher-degree cubature or Haar moments then. The 48-node rule alone cannot certify those reciprocal integrals. The remaining per-pin dense Schur cost is cubic in 47, before covering the pin space. Common positive scalar factors of powers must be tracked consistently in the ratios and Z.

### Direct angle envelope

For a labeling let U_s be the product of n+1 over the six reduced edges. The squared absolute value of the normalized feature is at most U_s: absorb each unitary into one incident vertex tensor, then apply Cauchy–Schwarz over one edge index at a time to the product of absolute vertex tensors. Each sum touches precisely two vertices, replacing each tensor by its partial square norm, preserving its full square norm. For a single monochrome cycle the feature is a character up to phase; use the sharper U_s=(n+1)^2. Hence the normalized degree-two D lies in [1-e,1+e] for e=sum_{s nonempty} C_s U_s. This bound can become inconclusive. Arbitrary endpoint weights in a pinned joint law are harmless for the following reason.

If the bridge's adjacent pair density factors as D(x,y) times a positive function of x and a positive function of y and 0<m<=D<=M, two rows of the forward conditional have likelihood ratio with maximum divided by minimum at most (M/m)^2. For a unit-mean likelihood r in [l,u], TV <= (u-1)(1-l)/(u-l) by the chord majorant of (r-1)_+. Maximizing at fixed u/l gives (sqrt(u/l)-1)/(sqrt(u/l)+1). This bounds the oscillation contraction of conditional expectation by v=(M-m)/(M+m), in either time direction. Thus the self-adjoint positive operator K1=L*L has oscillation contraction at most v². Its nonzero centered eigenfunctions are bounded (bounded conditional density relative to its own marginal; the fixed compact pin also has positive continuous factors). The kernel is Hilbert–Schmidt at every fixed pin, so the centered L² spectrum lies in [0,v²]. Positivity of K2 and the exact constant mode now give (1+q)K1-K2<=qI whenever (1+q)v²<=q. At stride d the pair transition factors into d conditional steps on the same segment, each with the same tilted-row bound, giving v^(2d).

For the polynomial choose m=1-e,M=1+e when e<1. For the original shifted temporal Wilson exponential choose m=1-e, M=(1+e)[exp(2b)/p2(2b)]^9 in the same z^9 normalization. Indeed exp(u)/p2(u) increases on [0,2b], and all link weights in the gauge integral are positive. The actual spatial exponential and the return arc only modify endpoint weights. This directly tests the original one-step bridge with no period-dependent charge. If using a computed polynomial pencil instead, N35C (4) still charges the full ring, with c=[p2(2b)exp(-2b)]^9 [p1(b_s)exp(-b_s)]^6 for the shifted exact factors and H<=c^(-P/2)-1. These are two distinct arguments.

## Scope and verification

Exact reader and registration in ledger/evidence/YM-N38/. Run python3 corner.py in that directory. The comparison pertains to an open finite corner. It supplies no spatial-volume limit, full-graph Wilson conclusion or continuum estimate.

Independent Grok 4.7 derived the same 47=15+20+12 count and the tilted conditional-row and compact self-adjoint oscillation argument. Receipt SHA-256: 6b33cf4895a7c628eb01458a289b5109c8dddc8cfde626502bf6117e87c9e24b. The reviewer did not audit the interacting Gram arithmetic. The frozen reader returned all five polynomial signs at q=1/2 positive, and ordinary-law signs at beta=0,.1,.5. The direct shifted-polynomial comparison remained inconclusive at 1 and 2.3898. See the separately registered all-spin extension.
