# Fixed-box weak coupling on a four-dimensional SU(2) lattice with open spatial boundaries

## Result and labels

**Conjectured** under the program convention for a paper argument pending independent cross-family review. Consider the physical Wilson action with equal positive couplings β on a spatial cube of L edges per side, with all spatial boundary links integrated and all spatial and temporal plaquettes of the complex weighted equally. Time is periodic. Put H_m=log(Z_m²/Z_{2m}) on the same spatial cube for the two time periods. For every integer m≥2 and fixed L=2m,

    lim_{β→∞} H_m ≥ log(1+6 exp(−√2 π)) > 1/45.

This is a lower bound on the physical compact integral in an ordered limit. It gives an explicit instance where adding two extensive spatial directions changes the finite-strip seed test. The bare coupling tends to infinity at each fixed lattice size. There is no rate here for how large β must be as a function of m. The program asks for a seed in periodic space along its physical scaling trajectory.

**Reproduced** for the independent edge-incidence determinant checks on L=1,2 below. All spectral multiplicities in the displayed lower bound also follow analytically.

## Compact weak-coupling limit on the open cube

We give the extension of the finite-dimensional argument in `YM-R80a-physical-two-square-strip.md`. There are V=(L+1)³ vertices and E=3L(L+1)² edges. Pin a spatial tree on every slice. Write Q=E−V+1=2L³+3L², let C insert its Q chord variables, D the pinned E-by-(V−1) gradient, and B the face-by-edge oriented boundary matrix mapping edge fields to their linearized plaquette curls. After fixing the temporal links at the root along an open time chain the remaining root holonomy is g, integrated with normalized Haar measure. At fixed g the compact action has one minimum. Vanishing of every spatial plaquette imposes flatness, and every spatial loop contracts by faces in this open complex. In tree gauge all chord holonomies are then identity. Temporal plaquettes along tree edges force each temporal link to equal the temporal root link on that bond. The final twist remains a single simultaneous conjugation on all colors.

For fixed finite L and n the normal variables consist of Q spatial chords and V−1 temporal auxiliaries per slice, or 3En real coordinates in all. The Hessian of the shifted action in rescaled Lie algebra coordinates is the sum of |BCx_t|² and |C Δ_g x_t + D y_t|² with the pinned root y=0 and the final color rotation in Δ_g. The connected simply connected cube has ker B=im D, since an edge field with vanishing circulations is the gradient of its path integral from the root. Thus BC is injective and D has full column rank. The Hessian is strictly positive uniformly over compact g at each fixed L,n. As for the strip, smooth Taylor expansion on a uniform neighborhood and compactness away from the minimizing section justify Laplace integration and domination. Spatial and temporal flat gauge stabilizers do not introduce another quotient of the normalized final dg.

Let U have orthonormal columns spanning ker Dᵀ, and use edge-cycle coordinates w=UᵀCx. Integrating y removes the exact part of the electric term, giving |Δ_g w|². Since B annihilates im D, the magnetic form in these coordinates is wᵀ UᵀBᵀBU w. The coordinate change is nonsingular: if Cx is an exact field that vanishes on a spanning tree, its potential is constant and x=0. All its Jacobians, the pinned Gaussian determinants and local Haar volume factors are per-slice constants independent of g and n. The leading β factor is β^(−3En/2) times a constant to the nth power in the shifted convention. The spatial operator is positive definite on ker Dᵀ. Diagonalizing it gives a three-vector oscillator for each positive spatial eigenvalue μ, with level ratio exp(−ω), cosh ω=1+μ/2. The g integral projects the product Fock space onto global adjoint color singlets. For every fixed n≥2 the compact partition function, after division by this per-slice normalization including the oscillator vacuum, tends to the vacuum-normalized trace on those singlets. In particular H_m tends to the corresponding Gaussian H_m at each fixed m,L by applying this statement at n=m and n=2m.

## Open-cube modes and the color constraint

On one interval of L edges the vertex-to-edge difference matrix has squared singular values s_k²=4 sin²(πk/[2(L+1)]), k=1,…,L, and a constant vertex zero mode k=0. To verify the endpoints, on edge variables the difference matrix times its transpose is the L-by-L tridiagonal matrix with diagonal 2 and off-diagonals −1. Its sine eigenvectors vanish at fictitious edge indices 0 and L+1. On a three-dimensional tensor product, use the paired vertex and edge singular vectors for each positive k_i and the constant vertex vector for k_i=0. At multiindex k the available edge components are precisely the p directions with k_i>0. The gradient has vector s=(s_{k_i}) in these components. The face differential sends v to the components s_i v_j−s_j v_i in the available coordinate planes. Hence the squared curl form is |s|²|v|²−|s·v|². Its transverse eigenspace has dimension p−1 when p≥2 and eigenvalue μ=Σ_i s_{k_i}².

The least positive μ is 8 sin²(π/[2(L+1)]). It has three independent real spatial modes, one for each placement of the zero in (1,1,0). Each of these oscillators transforms as a color vector. A pair from modes i≤j gives an independent color singlet by contracting the creation operators with δ. This accounts for at least six excited states, all at energy 2ω_min above the vacuum. The Hilbert space here includes all spatial modes with free spatial boundary. There is no extra projection onto their spatial symmetry types.

Normalize the Gaussian thermal probabilities by Z_m, with the vacuum weight before normalization equal to one. Their purity is at most the largest probability, which is 1/Z_m. With L=2m the lattice dispersion yields

    2mω_min = 4m asinh(√2 sin(π/[2(L+1)])) < √2 π.

Thus Z_m≥1+6 exp(−√2 π). For an elementary strict threshold check, √2 π<5 and e<3 imply exp(√2 π)<243. Using log(1+x)≥x/(1+x) gives log(1+6 exp(−√2 π))>6/249>1/45. This proves the stated fixed-box limit and an eventual strict inequality at each fixed m. The many higher singlets were unnecessary for this lower bound.

## Evidence and remaining problem

Run `python3 -B ledger/evidence/YM-R80a/open_cube.py` from the plan directory. It constructs every edge and face directly, forms the integer curl Gram matrix and computes three shifted determinants by exact fraction-free elimination for L=1,2. They agree with the determinants from the tensor-mode multiplicities, including the gradient kernel and the threefold lowest transverse mode. Output is in `ledger/evidence/YM-R80a/open-cube.txt`. The determinant calculation is a control of the spatial differential and free-boundary convention.

On periodic space there are spatial flat holonomies even after tree gauge, so the uniqueness and Hessian step above needs a new argument. On the open cube the smallest restoring eigenvalue already decreases on the order of L^(−2). The bounds used for the compact remainder depend on L and n. This leaves both the correlated growing-box limit and the periodic physical seed unresolved.
