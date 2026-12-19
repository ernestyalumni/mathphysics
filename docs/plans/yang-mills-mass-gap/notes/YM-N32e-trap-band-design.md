# YM-N32e — Registered exact leading trap-band matrix

## Proposed finite-dimensional consequence

Use N32cr's exact seven-dimensional zero-temperature kernel on the open Z2 four-cube and N32d's six known definite positive-energy singleton minima x_j. Let t=sqrt(r) and form the Euclidean symmetric block generator L(t)=sum_v(I-P_v(t)). In each update coset C of minimum defect d_C, its rank-one orthogonal projection has entries

    P_v(t)_{xy} = t^(d(x)+d(y)-2d_C) / sum_{z in C} t^(2(d(z)-d_C)).

It is analytic in t near zero. Let P project onto the seven singleton states (vacuum and trap fields), Q=I-P. L(0) leaves each fixed defect subspace invariant and Q L(0) Q is invertible, by N32c. Since each trap x_j is the unique minimum of every one of its update cosets, the coefficient L_1 acting on x_j is supported on states of defect five. Put V_{y,j}=number of vertex update cosets that contain both the defect-five state y and the trap x_j. Its sign in L_1 is negative. The diagonal coefficient of L_2 at trap x_j is the number of such incidences; off-diagonal L_2 terms between distinct trap states are zero. The vacuum cannot reach a defect-one state and has no first or second coefficient on this seven-state subspace. The dimension of defect five is 288 from the N32 energy histogram.

The six positive small eigenvalues obey

    lambda_j(r) = r eig_j(E) + O(r^(3/2)),
    E = diag(sum_y V_{y,j}) - V^T H_5^(-1) V,

where H_5 is the restriction of L(0) to defect-five states. Indeed the Schur equation on P has its first nonzero term at t^2 after eliminating Q, with the inverse of QL(0)Q on the L_1 image. The gap order r proved in N32d implies E is positive definite. All other eigenvalues are separated from zero at t=0 by finite-dimensional positivity. This calculation is on the exact full 131072-state quotient, with a 288-state finite solve dictated by the expansion.

Permutation of coordinate axes acts transitively on traps. Thus E has diagonal a, off-diagonal b for two axis pairs sharing one axis, and c for disjoint pairs. Its eigenvalues are a+4b+c (multiplicity 1), a-c (3), and a-2b+c (2). Nonnegative entries of V and the inverse M-matrix H_5 imply b,c<=0, so the symmetric constant trap combination gives the smallest eigenvalue. Exact degeneracies between these three values remain possible.

## Frozen predictions and exact decision rule

- The defect-five dimension is 288 and the trap count is six. Each known trap incidence sum is 18, by the direct calculation: root subset/complement gives two outgoing cost-one neighbors; three-, two-, one-outgoing-link vertices contribute 8,6,2 incidences respectively.
- H_5 is positive definite. Build its integer-scaled matrix from each update's minimum group (projector J/m on that group, diagonal identity on every state). Verify exact rational linear solves by multiplication. Construct E from two independently written quotient/coset algorithms, compare every entry and all three exact eigenvalues. Accept only if symmetry holds, all predictions pass, and the smallest value is strictly positive. No predicted numerical value for a,b,c is selected before data.
- Register and freeze both reducers before execution. Only 288-state rational arithmetic is required; equality components can separate the solve into smaller blocks. No GPU required for this exact subsection. The resulting prefactor is a precise future signed tensor-eigensolver benchmark, not a physical gap.

The ordinary Markov chain barrier and Schur perturbation approaches are established. The specific numerical six-trap effective matrix is a calculation on this fixed finite Z2 geometry.
