# YM-N29 registration — exact local intertwiners for two adjacent open SU(2) cubes

## Purpose

Extend the one-open-cube physical transfer controls of YM-R428c to the ordinary open 3x2x2 vertex graph with two adjacent elementary spatial cubes sharing a face. The geometry has actual degree-four vertices with two-dimensional intertwiner spaces already at fundamental labels. The objective is a bona fide gauge-projected electric tensor contraction and the exact quadratic magnetic response, with no collapsed geometry or replacement by scalar representation degeneracies. This is a finite-cutoff calibration for larger interacting transfer networks. Neither a fixed open patch nor its perturbative response proves the continuum mass gap.

This design is committed before any new table generation, numerical controls or simulation. The proof and predictions are fixed. A small CPU reader and CUDA producer will use the contraction specification below. Independent model-family review and an independent local recoupling reader are required before reliance. Do not adapt gate tolerances or case choices after seeing results.

## Graph and transfer operators

Spatial vertices are (x,y,z), x=0,1,2 and y,z=0,1. There are 12 vertices and 20 links, four degree-four vertices at x=1 and eight degree-three vertices at the ends. Count the 11 elementary square faces once (four xy, four xz, three yz). Use ordinary normalized SU(2) Haar. The physical Hilbert space is the subspace invariant under site gauges, with the full invariant intertwiner space at every vertex.

Let the integer n_e denote twice-spin on edge e and d_n=n+1. With electric cutoff J, labels are 0<=n_e<=J, and P_J projects onto exactly this physical subspace. D on each label assignment has eigenvalue d(n)=product_e a_{n_e}, where a_0=1 and, for physical temporal coupling t, a_n=I_{n+1}(t)/I_1(t). Let M=sum_faces (1/2)Tr U_p. The finite projected positive transfer is

```
A_J(s)=D_J^(1/2) P_J exp(s M) P_J D_J^(1/2).
```

A second derivative of the middle multiplication includes states outside P_J. In particular it is **not** the second derivative of exp(s P_J M P_J). That distinction matters even at J=0.

At s=0, Z_p=Tr A_J(0)^p equals the tensor sum

```
Z_p = sum_{labels n} product_e a_{n_e}^p product_v m_v(n),
m_v(n)=dim Inv(tensor_{e incident v} V_{n_e}).
```

Degree-four multiplicity is the number of twice-spin labels q allowed in coupling the first two incident representations and also the last two (each range from |n_i-n_j| to n_i+n_j in steps of 2). A dummy spin zero handles degree-three vertices.

Each plaquette multiplication flips representation parity on precisely its four links, and D, P_J commute with every separate link center flip. Therefore first derivatives of the trace vanish at s=0 and mixed second derivative terms between different elementary faces vanish. For integer p>=1, the exact second derivative is

```
R_p = Z_p''(0) =
 p sum_f [ B_f(0,p) + sum_{k=1}^{p-1} B_f(k,p) ],
B_f(0,p) = sum_{alpha in P_J, gamma physical}
             d(alpha)^p |<gamma,M_f alpha>|²,
B_f(k,p) = sum_{alpha,gamma in P_J}
             d(alpha)^(p-k) d(gamma)^k |<gamma,M_f alpha>|²,
M_f=(1/2)Tr U_f .
```

This follows by differentiating the p transfer factors and grouping pairs cyclically. For k=0, labels of gamma differ on the four marked edges only and may be as high as J+1 there; for k>=1 both label sets are cutoff at J. All summands are nonnegative. Original Wilson negative signs cannot be replaced by absolute matrix elements in general; this response is special because of the trace of two identical Hermitian insertions and the parity exclusion.

## Exact local marked factor

On each marked edge the output twice-spin n' is n+1 or n-1 (if n>=1). Multiplication of normalized Peter-Weyl matrix elements decomposes with the edge amplitude sqrt(d_n/d_n') and the two normalized Clebsch-Gordan coisometries at its endpoints. Identify all vertex incident representation spaces with outgoing spaces using the SU(2) unitary duality; an inverse orientation changes phases of unique edge Clebsch-Gordan maps but not the squared summed local amplitude. The two fundamental indices at a marked vertex contract using the unnormalized antisymmetric tensor epsilon=x⊗y-y⊗x, which implements the trace's unitary index pairing. Unmarked incident spaces are acted on by identity.

Let A_v(n,n') be the resulting local map from the invariant space of the original incident spins to the output invariant space, excluding the edge sqrt dimension ratios. Define H_v=||A_v||_HS² using orthonormal intertwiner bases (equivalently invariant inner products). After summing squared amplitudes over all vertex intertwiner indices, the exact weight for a marked label transition is

```
(1/4) product_{e in f} (d_n/d_n')
      product_{v in f} H_v(n,n') product_{v notin f} m_v(n).
```

Unmarked labels must agree. The 1/4 is from the normalized trace. SU(2) intertwiners must be kept in full; replacing m_v by 0/1 at degree four changes the physical dimension and the response.

One producer can use the polynomial realization V_n=Sym^n C² with basis x^(n-k)y^k and squared norm 1/binom(n,k). Invariant tensors are the weight-zero nullspace of the total raising operator x∂_y, an exact integer matrix. On V_n⊗V_1 the two equivariant maps are multiplication f⊗x/y↦fx/fy and the derivative map f⊗x↦∂_y f, f⊗y↦−∂_x f. The former is a coisometry, while the latter must be divided by sqrt(n(n+1)) to be a coisometry (verify on the highest-weight vector). Inserting epsilon then applying the two maps gives a rational unnormalized operator A, with the normalization squared product n(n+1) for every downshift. Given any rational basis B of the original invariant space, input Gram G=B^T D_in B and output image Gram H=(AB)^T D_out (AB), the exact squared Frobenius norm is Tr(G^-1 H) divided by that product. Verify the image is invariant. This avoids choosing phases and square roots in the local table; the independent model-family reader should instead use normalized Clebsch-Gordan coefficients and orthonormal intertwiner tensors or a direct Haar projector calculation.

## Tensor contraction and evidence format

Order each yz slice's vertices cyclically (0,0),(1,0),(1,1),(0,1). The four edges within the plane join successive vertices. For each slice fix the four incoming x-edge states l and the four outgoing x-edge states r (boundary absent edges have state spin 0). An unmarked edge state is n; a marked edge state is the allowed pair (n,n'). For each vertex i, define a tensor factor V_i(l_i,r_i,s_{i-1},s_i) equal to m_v or H_v, multiplied by the outgoing yz edge state weight. For fixed l,r the contraction of the four intra-plane edges is the cyclic matrix trace of the four factors, with the natural state ranges. Call it B_x(l,r). Then the complete open network is a contraction of B_0(0,l), B_1(l,r), B_2(r,0), with the products of the x-edge weights for l,r. Edge weights are a_n^p on unmarked edges and (d_n/d_n') a_n^(p-k) a_n'^k on marked edges; for k=0 omit a_n'^0=1 and allow J+1 output. Multiply 1/4 at the end for a marked response.

GPU contraction receives only dimensions, nonnegative vertex tables and edge weights; it need not know gauge theory. Each slice entry can be computed by splitting the four-cycle into two length-two matrix products and then contracting the two remaining state indices. A separate CPU oracle must use a different contraction order, e.g. general variable elimination or direct spin-label enumeration at J<=1. Weight all edges exactly once. Three representative marked faces suffice by graph symmetries: yz at an end (2), yz at the shared middle (1), any side face spanning one x slab (8). The producer must check equivalence of all 11 in the smallest nonzero-cutoff fixture before using representatives.

For exact checks use integer/rational fixture a_n=1 and a_n=2^(-n), with two prime modular arithmetic channels (default 1000000007 and 1000000009); all local table denominators checked invertible. Modular matching is an arithmetic consistency test, not an exact magnitude certificate absent an adequate reconstruction bound. Also report nonnegative FP64 finite-cutoff sums for t=1,2.3898,4 using convergent positive Bessel series for normalized a_n; no interval or rigorous spectral-gap claim from floating point. A further directed rounded contraction is a separate step.

## Predictions, gates and cases

1. In the J=0 electric model Z_p=1 for all p. The exact true-projection response is R_p=11p/4, including the k=0 insertions outside the cutoff. Every k>=1 term vanishes. The purity-cost quadratic derivative 2R_p/Z_p-R_{2p}/Z_{2p} is zero. The intentionally wrong exp(s P_J M P_J) mutant gives R_p=0 and must fail.
2. A single cube with J=1 has gauge-invariant rank 32: even fundamental supports are its cycle space (dimension 12-8+1=5), no higher intertwiner multiplicity at a trivalent vertex. For two cubes J=1, there are 512 even supports (cycle dimension 20-12+1=9); total rank strictly greater than 512 and at most 8192, because a degree-four vertex with four fundamentals has m_v=2. With an abstract edge fugacity x the coefficient of x^4 in the rank polynomial is 11, and odd total degree coefficients vanish by bipartiteness. Compute and report the full integer polynomial from the independent small-case reader.
3. The vacuum-to-fundamental plaquette transition has squared normalized trace amplitude 1/4: four edge dimension ratios 1/2, four local squared singlet norms 2, and the trace normalization. Verify degree-four local invariant dimensions with explicit raising/nullspace or CG controls. Verify every normalized marked factor and its reverse transition give identical full squared weight, including nontrivial shared-face intertwiners.
4. Exact modular gates: both primes match the independent contraction for all executed cases. No missing/duplicate case or silent rounding of rational factors. FP64 gates: nonnegative sums, relative agreement <=1e-10 for nonzero Z and individual B_f against the independent CPU contraction; absolute <=1e-12 for fixture zeros. Compare individual lag and face contributions before any summed R or purity derivative. No sign prediction for the interacting-coupling second derivative of purity at J>=1.
5. Registered order: J=0 p=1,2; J=1 p=1,2,4 (all 11 face symmetry check at p=2 fixture); then J=2,3 p=1,2,4,6, both rational fixtures and physical t values, as time allows. If a gate fails, stop the affected ladder, record failure and any corrected source pin before rerun. No silently skipped cases. No larger J or spatial volume until this pilot is reviewed.
6. Resource: prepare tables and code on low-priority CPU, one core per implementation, with monitor and STATUS claims. No GPU until N27S release at approximately 19:05 UTC. Choose an available RTX with fresh monitor; no laptop thermal contention. Initial GPU cap 500 MiB arrays plus context, <10 min per card. Use only small registered cases. Output hashes, exact source versions and compact summaries on the branch, with scratch raw files kept private. Cross-family review of the local recoupling proof and independent arithmetic reader must precede reliance.

## Interpretation

This pilot tests an actual noncollapsed open gauge network and its first interacting perturbation, including a true degree-four intertwiner. It does not compute the interacting trace at finite nonzero s, which needs higher-order / exact character contraction or controlled remainder. It has no cutoff-uniform or isotropic weak-coupling physical claim. A successful pilot determines whether this factorized spin representation is usable for a larger spatial patch.
