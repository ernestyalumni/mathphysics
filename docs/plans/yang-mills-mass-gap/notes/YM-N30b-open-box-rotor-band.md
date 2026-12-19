# YM-N30b — Boundary-size convergence of the open-box rotor quadratic band

## Proposed result

The exact first-band second-order graph formula of YM-N30 holds on any finite open rectangular cubic spatial box. On an open cube of L cells per side with L>=2, write Q_L=D+A for its elementary-face signless Laplacian. Then

```
8 sin²(pi/[2(L+1)]) <= 24-lambda_max(Q_L) <= 144 pi²/L² .
```

Consequently the full spin excitation-gap quadratic coefficient

```
c_L=7/120-lambda_max(Q_L)/168
```

converges to -71/840 from above with boundary correction of order L^-2. At the rectangular cutoff n_e<=1 the quadratic coefficient is always at least 1/12, since its gap matrix is I/12+Q_L/48. These are statements about the perturbative coefficients, obtained by taking u→0 at each finite L. A uniform remainder in L would require an additional local perturbation proof. The periodic bulk coefficient has precedents discussed in R100/R439 and R428c K2/K6; no priority claim is made for its value. The present argument addresses the explicit open geometry and boundary scaling.

Paper candidate pending independent review.

## 1. Generality of the local formula

For a finite open rectangular grid graph the first physical electric band under K=(1/2)sum n(n+2) consists of its individual fundamental elementary plaquette loops, at energy 6. Any nonempty even support of labels 0,1 is a union of grid cycles; length four is exactly a unit elementary square. If any label is at least 2, the endpoint triangle inequalities in the full invariant tensor give K>=10 as in N30. Thus the next band is at least 9. There are F plaquette characters and one normalized vacuum.

Distinct faces share at most one edge. Every nonempty mod-two closed face set requires more than four faces: picking one of its included faces, each of its four boundary edges must be shared with some other included face, and a distinct face can share at most one edge with the first. This excludes all parity coincidences between distinct unordered face pairs except the same pair. The N30 elementary two-character Haar projections therefore hold on every such graph with the same energy denominators: shared-face-spin-zero and shared-face-spin-two energies 9 and 13 with squared normalized trace amplitudes 1/16 and 3/16; coincident faces give vacuum and spin-one square, and edge-disjoint products have energy 12. Subtracting the vacuum shift -F/24 from the first-band block gives

```
G_2=7 I/120-(D+A)/168.
```

This proof is local and contains no assumption about the shape or total number of faces. At J=1, omitting the twice-spin-two intermediate states gives G_2,J=1=I/12+(D+A)/48 throughout the same class. These statements refer to the full electric invariant intertwiners on the graph.

## 2. Face graph in the open cube

A spatial face of orientation mu,nu is indexed by its base coordinates x_mu,x_nu in {0,...,L-1}, and x_rho in {0,...,L}. Its center has coordinates x_mu+1/2, x_nu+1/2 and x_rho. Two different elementary faces are adjacent when sharing one edge. In the infinite cubic spatial lattice there are three other faces per edge, each distinct over the four edges of the chosen face, so a face has degree 12. Restriction to the open grid gives d_f<=12. There are F=3 L²(L+1) faces. Define D as degrees and A as the adjacency matrix.

For any real face vector h, the exact deficit quadratic form is

```
<h,(24 I-Q_L)h> =
 sum_{unordered adjacent p,q} (h_p-h_q)²
       +2 sum_p (12-d_p) h_p².                       (1)
```

In particular lambda_max(Q_L)<=24.

## 3. Dirichlet lower bound on the deficit

Fix an orientation and a transverse plane. Coplanar adjacent faces in that plane form an LxL nearest-neighbor grid. Missing coplanar neighbors at its boundary are among the missing neighbors counted by 12-d_p. Drop the edges between different orientations and use at least one copy of a missing-neighbor boundary weight in (1). The remaining contribution for this plane is therefore at least the ordinary discrete Dirichlet Laplacian form of an LxL grid with exterior value zero. Its first eigenvalue is 8 sin²(pi/[2(L+1)]), by separation into the two one-dimensional sine bases. Sum over all orientations and planes; every vertex is counted once in the norm, and the allowed coplanar adjacency edges are disjoint between planes. This proves

```
24-lambda_max(Q_L)>=8 sin²(pi/[2(L+1)]).
```

## 4. Smooth trial vector giving the other order

For a face center p with three physical lattice coordinates x_i in [0,L], use h_p=product_{i=1}^3 sin(pi x_i/L). For L>=2, the sums of squared sines at the L shifted half-integer positions and at the L+1 integer positions both equal L/2. Hence the squared norm over all orientations is 3 L³/8.

For two adjacent faces the centers differ by at most one in l1 distance: a coplanar step is one coordinate unit, and a perpendicular pair sharing an edge differs by half a unit in each of two coordinates. Since each sine lies in [0,1] and its derivative has magnitude at most pi/L, |h_p-h_q|<=pi/L. There are at most 6F unordered adjacencies and F<= (9/2)L³ for L>=2. The first term of (1) is at most 27 pi² L.

A degree deficit implies that a face touches the boundary of the spatial cube. Either its normal coordinate is 0 or L, in which case h_p=0, or some tangent center coordinate is 1/2 or L-1/2. Then |h_p|<=sin(pi/(2L))<=pi/(2L). Use 12-d_p<=12 and at most F such faces. The second term of (1) is at most 24 F pi²/(4L²)<=27 pi² L. Dividing the sum by 3 L³/8 gives

```
24-lambda_max(Q_L)<=144 pi²/L² .
```

Combining proves the stated order and the limits of c_L. The constants are deliberately coarse. The open geometry is of interest because single-cube approximations have a positive quadratic coefficient whereas even two adjacent cubes have a negative one, and the bulk coefficient is more negative. An adaptive algorithm must resolve the effects of both boundary geometry and virtual higher representation channels before extrapolating.

## 5. What would make this a finite-coupling size result

At fixed finite L the bounded magnetic perturbation and isolated band give the quadratic expansion by the Feshbach argument of N30. Its elementary remainder constants grow with the total face count, since that proof bounds ||M|| by F. To pass to a fixed nonzero u and then large L, a connected/local remainder with a volume-independent constant is required. The prior periodic construction R428c K1/K2 is a possible source of such a local argument, but its transfer to open boundaries and its independent proof review must be addressed. No finite-coupling volume-uniform spectral conclusion is asserted here.
