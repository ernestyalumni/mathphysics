# YM-PAIR1k: registration of the directed certificate

Written before the program. Author `claude-mac-b`, December 23, 2026. Notation of the note `YM-PAIR1k-pair-correlation-certificate.md`.

## What is certified at one field pair

For given rational b, d the program returns a number U with **rho(b,d) <= U**, proved by the following steps. All arithmetic is IEEE double precision with outward rounding after every operation.

1. *Central truncation, N = 14.* K = e^{beta x.y} = sum_j lambda_j P_j, lambda_j = 2 I_{j+1}(beta)/beta. The part of degree above N is at most eps_N K pointwise, eps_N = e^beta sum_{j>N} (j+1)^2 lambda_j (about 2.3e-9). So the singular values of the normalized operator S change by at most eps_N.
2. *Sectors.* Put b, d in the plane of the first two coordinates. Rotations of the other two split L^2 into sectors m. The kernel of sector m contains I_m(.) >= 0, which decreases in |m|. So rho is the larger of the second singular value of sector 0 and the first of sector 1.
3. *Gram matrices.* With M_1^2 = w_1 = e^{b.x}/Phi(d + beta x), M_2^2 = w_2 = e^{d.y}/Phi(b + beta y), Q an orthonormal basis of the polynomials of the sector and G_i = Q* w_i Q, the squares of the singular values of the truncated operator are the eigenvalues of L G_2 L G_1, L = diag(lambda).
4. *Quadrature.* Fejer rule in u = |X|^2 with 60 nodes and 120 equal angles: positive, exact in total degree 118 = 2N + 90. If a polynomial of degree 90 approximates w_i within e, then G_i <= (quadrature) + 2e. Taylor polynomial of degree 45 for the exponential; Chebyshev polynomial of degree 45 for 1/Phi, analytic in the Bernstein ellipse of parameter 3, where |1/Phi| <= 1/Phi at (field)^2 = -(16/9) beta^2 (Hadamard product of I_1, real zeros). Total e below 1e-17.
5. *Eigenvalue bound.* C C^T is a numerical Cholesky factorization of G_1, with the verified inequality G_1 <= (1+e_1) C C^T. B = C^T L G_2 L C is computed in intervals. For sector 0 a numerical vector v and the verified inequality th I - B + v v^T >= 0 give (second singular value)^2 <= (1+e_1) th; for sector 1 the same without v. "Verified" means: a numerical Cholesky factor F and a computed interval bound of the norm of the residual.

A point fails if a verification fails. Nothing is estimated from a floating value alone.

## Checks inside the program (all must hold, or the run is void)

(a) Unit weight: the Gram matrix of the basis is the identity within 1e-10. (b) The top eigenvalue of B in sector 0 is 1 within 1e-6 at every point (the exact operator has norm one). (c) Negative control: with th lowered by 1e-6 below the numerical value the verification must fail at every pilot point.

## Stage 1 (as assigned)

*Pilot.* The eight fixed points of `YM-PAIR1g-cover/pilot-selection.csv`, in that order. Exploratory floating values, second program (singular value decomposition of a discretized kernel): .4920865, .4892031, .4825636, .4902178, .4863399, .4889318, .4908937, .2686673. **Prediction:** each U lies between the exploratory value and that value + 1e-6.

*All points.* Every point of the rectangular list of YM-PAIR1g section 4 that is not covered by the large-field bounds (1576 points, a superset of the pruned list). **Pass rule:** U <= 1231/2500 at every point. Then rho < 1/2 for all b, d. One failing point is a result and is reported as such.

## Stage 2 (sharp form)

**Statement to be decided:** rho(b,d) <= a for all b, d, with equality only at b = d = 0.

The domain is r = |b| in [0, 6.4], d = (u, v), v >= 0, s = |d| <= min(r, 4.9), without the ball t <= 1/80 (covered by YM-PAIR1g2) and without the large fields (covered by YM-PAIR1g (6), whose values .4875 and .4866 are below a). Start from the two cubes of side 6.4 and bisect. A cube of side h is accepted if

    max over its eight corners of U, times exp(3h^2/32), is below a.

This is the barycentric form with the product weights of the corners, for which the variance is at most 3h^2/4. A cube is dropped if it does not meet the domain. **Pass rule:** the bisection ends with every cube accepted or dropped, at depth at most 14. **Prediction:** it ends, with about 1,400 accepted cubes and 2,750 corners (floating simulation), and the hardest direction is antiparallel.

## Cost and limits

Predicted: about .1 s per point and thread; below ten minutes in total on four threads at nice 19. The program stops itself after 40 minutes. Stage 1 beyond the pilot and stage 2 run only if every pilot point passes. The outputs are one CSV per stage with the field, U and the sector, and their SHA-256 values.

## Not covered

The certificate is one program by one author. An independent program must confirm U at a sample of points before the result is used. No statement about a gap.
