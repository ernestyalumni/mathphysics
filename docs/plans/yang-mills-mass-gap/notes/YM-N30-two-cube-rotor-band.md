# YM-N30 — Exact quadratic excitation dispersion for two adjacent open SU(2) cubes

## Result

Consider the full gauge-invariant SU(2) rotor Hamiltonian on the open 3x2x2 vertex graph (two elementary cubes sharing a face), with electric normalization

```
K = (1/2) sum_e n_e(n_e+2),   H(u)=K-u M,   M=sum_{11 faces f} (1/2)Tr U_f .
```

Here n_e denotes twice-spin in the Peter-Weyl basis. The magnetic term is the multiplication operator and all representation labels are allowed. In the first electric excitation band, the vacuum-subtracted second-order effective matrix has the exact form

```
G_2 = (7/120) I - (D+A)/168,
```

where A is the adjacency matrix of elementary faces that share an edge, and D is its ordinary degree diagonal. The lowest gap obeys

```
Delta(u)=6+u² [7/120 - lambda_max(D+A)/168]+O(u^4).
```

For the two-cube graph the largest eigenvalue is in (11.1,11.2), so the quadratic coefficient is strictly negative. In contrast the same graph formula for one open cube gives +3/280. One can prove the explicit all-spin bound

```
Delta(u) <= 6-u²/200   for 0<|u|<=1/1000 .
```

The graph-size change reverses the leading shift, a finite open-boundary effect. This is a paper candidate awaiting independent model-family review. No numerical computation is required. It complements the N29 squared magnetic tensor control and the one-cube rotor study of R428c. It provides no uniform continuum result.

## 1. The unperturbed physical band

The finite spatial graph has compact link groups and normalized Haar. The physical Peter-Weyl decomposition is indexed by edge representations and invariant vertex tensors. K is diagonal in those labels as displayed above, and has compact resolvent (finite number of labels and tensor multiplicities below each energy). It has one vacuum, the constant function.

If all labels are 0 or 1, the spin-one-half occupied edge support has even degree at every vertex, by SU(2) parity. Every nonempty even support is a union of cycles. The graph is bipartite and simple, so at least four edges are occupied. Four occupied edges form one elementary square; the unique invariant configuration of that loop is the character chi_f=Tr U_f. Its squared Haar norm is one, because each plaquette holonomy is Haar. Distinct squares are orthogonal by independent link Haar integration or link-center parity. There are 11 such squares, at electric energy 6. Any larger nonempty even fundamental support has at least six occupied edges and energy at least 9.

If some edge has n>=2, its incident vertex tensors impose that the sum of the other incident twice-spins at each endpoint is at least n. This is the elementary SU(2) tensor-product spin condition. The other edges of the two endpoints are distinct, since the graph has no parallel edges. Their energies are at least (3/2) times their twice-spin sums. Thus this assignment has energy at least 4+6=10. This proves that the first band is exactly the 11 plaquette characters at energy 6 and all remaining excited energies are at least 9. Write P for the first-band projection. The magnetic norm is at most F=11.

## 2. Exact intermediate products and coefficients

On ordinary Haar define the normalized loop vectors phi_f=chi_f. Then M phi_f=(1/2) sum_g chi_f chi_g. Its full intermediate spectral projections can be computed using only three cases.

* If g=f, character multiplication gives chi_f²=1+chi_(spin 1)(U_f). These orthogonal normalized components have K energies 0 and 16, with squared amplitudes 1/4 each after the magnetic factor 1/2.
* If f,g are distinct and edge-disjoint, their product is a pure fundamental assignment of eight distinct edges with energy 12, even if the two square loops meet at a vertex. Its squared norm is one because the edge variables are independent. The magnetic amplitude squared is 1/4.
* If f,g share one edge, orient that edge as needed (the trace equals its inverse trace for SU(2)). The two other three-edge segments are disjoint and have independent Haar products. The total product has squared norm one by integrating those paths conditional on the shared link. Projecting onto the trivial representation of the shared link means integrating over it. The character convolution identity

```
integral chi(AU) chi(U^-1 B) dU = (1/2) chi(AB)
```

gives (up to orientation) one six-edge fused loop, with norm squared 1/4. This identity follows directly from normalized fundamental matrix element orthogonality, and the resulting loop uses six distinct edges. The remaining projection is the shared-link twice-spin 2 channel (fundamental times fundamental is 0 plus 2), of norm squared 3/4. Their energies are respectively 9 and 13. Including the magnetic 1/2 gives squared amplitudes 1/16 and 3/16. These norms include every possible invariant tensor at a shared degree-four vertex.

The first-order vacuum and first-band diagonal blocks of M vanish. For the first band this can also be seen by center parity: the product of three distinct face-boundary indicators cannot vanish, and repeated faces do not change that conclusion. The open two-cube complex has only two generators of the kernel of the mod-two face boundary, namely its two cube surfaces (six faces each, sharing one face). Their sum has ten faces. In particular a nonempty parity relation cannot contain at most four distinct faces. This follows from contractibility of the rectangular cubical complex, or by tracing adjacent exterior face indicators at each edge.

For f!=g, intermediate products in M phi_f and M phi_g can share the same edge parity only when they use the same unordered distinct pair {f,g}, or when both original products square a face. This is because the difference of two pairs contains at most four distinct faces. In the latter case their spin-1 plaquette components have different label support and are orthogonal; only the common vacuum term overlaps. In the former case the products are the same function, so each intermediate projection contributes its squared norm, including its sign in the energy denominator. There are no unaccounted off-diagonal overlaps.

The unperturbed vacuum's second coefficient is -F/(4*6)=-F/24. On the first band the second-order effective matrix is W=P M (6-K)^{-1}_{P^perp} M P. For its diagonal, the identical-face contribution is 1/24-1/40=1/60. Each edge-disjoint other face contributes -1/24. Each adjacent face contributes -1/48-3/112=-1/21. Therefore

```
W_ff = 1/60-(F-1)/24-d_f/168.
```

For f!=g, the vacuum contribution is 1/24. The pair contribution is -1/24 if edge-disjoint, or -1/21 if adjacent. Thus W_fg=-A_fg/168. Subtracting the vacuum's second coefficient gives the stated signless-Laplacian formula G_2 exactly.

## 3. Graph and lowest branch

In the two-cube graph there are two end yz faces, the shared middle yz face, and eight side faces. End faces have degree 4, the shared face degree 8, and each side face degree 5: it shares two longitudinal edges with neighboring side faces in the same slab, the outer transverse edge with the end face, and the middle transverse edge with the middle face and the corresponding side face in the other slab. The adjacency graph is connected.

The positive Perron vector of D+A is invariant under the graph symmetries and therefore constant on these three orbits. If its orbit coordinates are a,b,c, its eigenvalue equations use the quotient matrix

```
Q_orbit = [ [4,0,4], [0,8,8], [1,1,8] ].
```

Its characteristic polynomial is

```
P(lambda)=(lambda-4)[(lambda-8)^2-8]-4(lambda-8).
```

It is negative at 111/10 and positive at 56/5, and strictly increasing for lambda>=11 by elementary differentiation. At a root above 11, take c>0 and solve a=4c/(lambda-4), b=8c/(lambda-8); the third equation is exactly the polynomial. This positive vector on the full graph identifies the root with the Perron eigenvalue. Hence lambda_max>11, and

```
lambda_min(G_2) < 7/120-11/168 = -1/140.
```

For the one-cube graph each face has degree 4 and the constant positive vector has eigenvalue 8, so the corresponding second coefficient is 7/120-8/168=3/280. This reproduces the earlier one-cube coefficient by a graph-local Haar argument, subject to the same normalization.

## 4. A full-Hilbert-space uniform remainder near zero

For |u|<=1/44, min-max shifts all eigenvalues by at most F|u|<=1/4. Thus the ground energy lies within 1/4 of zero, the 11 first excited eigenvalues within 1/4 of 6, and the other eigenvalues at least 9-1/4. All operators below act on the full physical Hilbert space. Let Q=I-P.

On the first band use the Schur complement

```
F_u(lambda)=6 I-lambda I-u² P M Q R_u(lambda) Q M P,
R_u(lambda)=(QKQ-u QMQ-lambda)^-1.
```

For lambda within 1/4 of 6, ||R_0(lambda)||<=4/11, ||R_u(lambda)||<=2/5. Any band eigenvalue satisfies |lambda-6|<=F²u²*(2/5)<49u². In this smaller range the resolvent identity yields

```
||R_0(lambda)-R_0(6)|| <= 49 u² (4/11)(1/3),
R_u(lambda)=R_0(lambda)+u R_0(lambda) QMQ R_0(lambda)
              + u² R_0(lambda) QMQ R_0(lambda) QMQ R_u(lambda).
```

The middle, first-order-in-u term vanishes when sandwiched between P M Q and Q M P. Indeed there is a link-center sign transformation flipping every plaquette (assign pi flux in each elementary coordinate plane, or use contractibility with six faces per cube), which commutes with K and acts as minus identity on the first band. The three magnetic factors anticommute with that parity, and resolvents at u=0 and Q commute with it. The last term's norm is at most u²(4/11)^2 F² (2/5). Multiplying the sum of the two error bounds by u² F² gives <1600 u^4. Consequently throughout |lambda-6|<=49u²,

```
||F_u(lambda)-(6 I-lambda I+u² W)|| <=1600 u^4.
```

This proves the needed lowest-eigenvalue comparison using inertia, not just the distance of one eigenvalue to an unspecified branch. If w_min is the lowest eigenvalue of W, test lambda=6+u² w_min±1600u^4. Since ||W||<=F²/3, both test points obey |lambda-6|<49u² and lie in the first-band interval. The Schur complement at the lower test point is nonnegative, and at the upper point has a nonpositive direction. By congruence with the Schur block, the spectrum of H has its lowest first-band eigenvalue between these endpoints (strict inequalities can be obtained by arbitrarily small perturbations of the tests). In this interval the Q-block contributes precisely one eigenvalue below lambda, by the vacuum and >=9 bounds on QKQ and bounded perturbation. This establishes the identification of the band and its lowest branch.

For the vacuum projection P_0 use the same argument with Q_0 spectrum >=6, |lambda|<=1/4, ||R_0(lambda)||<=4/23, ||R_u(lambda)||<=2/11 and |lambda|<=22u². Its first-order-in-u resolvent correction again has the wrong parity. The error after multiplying the two resolvent estimates by u² F² is bounded by

```
u^4 F² [22 (4/23)(1/6) + (4/23)^2 F² (2/11)] <170 u^4.
```

Hence the vacuum eigenvalue differs from -F u²/24 by less than 170u^4. Combining gives

```
|Delta(u)-6-u² lambda_min(G_2)| <=1770 u^4 .
```

Finally, for 0<|u|<=1/1000, 1770 u²<1/140-1/200, so Delta(u)<=6-u²/200. This is a bound on the full two-cube rotor, with no discarded electric labels or finite-spin spectral approximation at this stage.

## 5. Follow-up tensor target

The graph-local calculation determines exact low-band coefficients that a signed recoupling implementation must reproduce. N29 alone computes squared local marked factors, so it cannot determine signs needed for general powers of the magnetic Hamiltonian. A signed spin-network matrix on this geometry, with the full degree-four intertwiner basis, would allow sparse adaptive low-band calculations at finite anisotropy. The separate N30 task records the intended controls. A rigorous finite-coupling enclosure needs projection and return-tail estimates, rather than an inference from second order alone.


## 6. Fundamental-only Hamiltonian truncation gives the opposite sign

Let P_1 retain all physical label assignments with n_e<=1, including every degree-four intertwiner. Consider the Galerkin Hamiltonian P_1 H(u) P_1 on that subspace. This is a different operator from the full H(u) even though the entire unperturbed first band is retained.

The same perturbation calculation now omits every intermediate twice-spin 2 contribution. The identical-face contribution to W_ff becomes 1/24 from the vacuum alone. Each adjacent other face contributes only -1/48 from the shared-link trivial channel, and each edge-disjoint other face still contributes -1/24. For f!=g the off-diagonal vacuum term cancels a disjoint pair and leaves +1/48 for an adjacent pair. The vacuum second coefficient remains -F/24, since M acting on the vacuum produces only the fundamental face loops. Thus the truncated vacuum-subtracted second-order matrix is exactly

```
G_(2,J=1) = (1/12) I + (D+A)/48.
```

The matrix D+A is positive semidefinite because x^T(D+A)x=sum_{edges (i,j) of the face graph}(x_i+x_j)². Hence the truncated lowest coefficient is at least 1/12, whereas the full coefficient is less than -1/140.

Both the projected magnetic norm and the projected complement's unperturbed gap satisfy the bounds of Section 4, so its same Schur calculation gives absolute fourth-order error <=1770 u^4. For 0<|u|<=1/1000,

```
Delta_(J=1)(u) >= 6+u²/13,
Delta_full(u) <= 6-u²/200.
```

The finite fundamental-only tensor space has the correct physical invariant dimension (868 here) and contains the exact unperturbed vacuum and first excitation band. Nonetheless its rectangular local spin truncation reverses the sign of the first interacting gap correction. The missing intermediate spin-one channels enter at order u² through excursions outside the retained space. This is an exact finite-geometry control for a spectral calculation that assigns errors to an adaptive tensor or spin restriction. It does not quantify the effect of higher cutoffs at physical isotropic coupling.
