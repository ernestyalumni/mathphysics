# YM-G03d. Independent review of the first bound and the support of the source

## Status

The independent review labeled R78 in the program queue accepted the original electric-curvature paper argument at `4c01ee4`. Its author rederived the finite transfer and constants by hand and did not execute the computational checks. That verdict applies to the first volume-uniform positive floor for a temporal face and the ordinary one-link coboundary. The growing-coupling result at `a505dfa`, the fixed-box corollary at `4e18d0f`, and the two-ray result at `6510dbb` were subsequent papers and require their own independent reviews. The program's ledger classification for a new paper argument remains conjectured pending the program's acceptance procedure.

## Reconciliation

- The physical transfer and its factors satisfy $[P,A]=[P,C]=[K,C]=0$. Generally $[A,C]\ne0$: multiplication by the spatial Wilson weight mixes edge representation labels. The trace derivative cycles the inserted Casimir, and the complex interpolation uses the Schatten norm of $e^{sC/2}K^{1/2}WP$. Neither needs commutation of $A$ with $C$. The review's contrary incidental assertion does not enter its lower or upper bounds.
- The first upper bound also follows from $\operatorname{Tr}(P X)\le\operatorname{Tr}X$ for the positive unsourced $X=(WK_{-t}W)^L$, since $P$ is an orthogonal projector commuting with $X$. Keeping the projector is essential for the stronger spanning-tree upper bound in the subsequent note.
- For a canonical one-link coboundary, the three incoming positive links have different tails and are edited by ordinary left translations at those tails, unlike the backward same-base auxiliary rays of the two-ray paper. A gauge rotation at one tail reverses its color component while fixing a second left generator at another tail, including when it acts on that link's head by a commuting right translation. Thus the three singleton contributions give $3a$ and the outgoing contribution is a generator square with nonnegative expectation. This independently verifies the original $3c(\beta)$ estimate.
- The spatial link count and the spatial face count are both $3L^3$ in the three-dimensional periodic cube. The first proof uses the former for the heat kernel and the latter for the magnetic measure. Also $0<r=(\log z_1)'=\mathbb E_\beta\tau<1$, since $\tau$ is nonconstant with values in $[-1,1]$ and the positive tilt favors larger values. Thus $u\le4/117$ suffices for its elementary logarithm estimate.
- The heat-trace variational argument on a spatial cube works for every positive integer temporal extent $N$, replacing the physical trace power and the number of independent slices $L$ by $N$. Even for one temporal step, direct integration of its single seam projector yields $\int dU\,da\, W^2(U)\prod_e k_\beta(h_e a_x U_e a_y^{-1}U_e^{-1})$. Cyclicity and central convolution give the same single-face characteristic trace. The four-dimensional orientation decomposition in the two-ray paper uses the full axis symmetry of the isotropic four-torus.
- The compact single-square calculations compare normalizations of generator rotations and the heat derivative. The cubic floor lines evaluate the analytic lower bound. They are not independent cubic Wilson measurements.

## Extended sources

The original floor already applies to every support profile confined to one oriented face type, such as $b=dA$ for $A_0(x)=f(x_1)$ and all other $A_\mu=0$. Distinct base vertices have zero source covariance by independent vertex rotations. The Hessian is exactly $h_0\sum_v|b(v)|^2$ for that one orientation, even for slowly varying $f$. The appropriate restriction is on the original vertex frames and the source norm, not on the diameter of the support.

The later two-ray paper and the growing-coupling paper give a stronger statement, subject to their own independent reviews. For an arbitrary deterministic face array $b$ in the original vertex frames, including mixed colors and orientations,
$$
 \tfrac12 a\sum_p|b_p|^2\le -D^2\log Z(0)[b,b]\le\tfrac32 a\sum_p|b_p|^2,\qquad a=-h_0 .
$$
For example take a four-dimensional isotropic lattice with lattice spacing $\delta$, and phases $b_p=\delta^2 g_{\rm bare} F_p$ with $g_{\rm bare}^2=4/\beta$. Suppose $\delta^4\sum_p |F_p|^2\to I>0$, $\beta\to\infty$, and $L^3\ge\log\beta$. The resulting curvature has positive limit inferior at least $2\kappa I$ and limit superior at most $6I$, where $\kappa=b_{\rm const}e^{-3/2}/(B+3)>6.09\times10^{-5}$ is the coefficient in the growing-coupling note. The first floor by itself does not supply this statement. Other scaling factors require their own norm calculation.

A full pullback of link variables has a change-of-variables identity for its induced sources and Jacobian. Transporting colors without specifying and checking a common link change does not alone give an exact straight-source Ward identity. None of these curvature estimates proves a transfer spectral gap, exponential clustering of physical observables, or a continuum mass gap.
