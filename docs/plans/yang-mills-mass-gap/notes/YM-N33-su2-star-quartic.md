# YM-N33 — Exact SU(2) center-flux star minima and quartic conditional scale

## Result and scope

The six Z2 center-flux configurations of N32d also give exact coordinate-wise global minima of the ordinary SU(2) Wilson action with an outgoing-link vertex block on the open unit four-cube. One block can have a quartic, rather than quadratic, conditional minimum even after removing gauge freedom. This provides an explicit bad-boundary stress test for conditional tensor variance and good-chart Hessian methods. It gives no slow-spectrum inference for the actual SU(2) physical-scale block generator.

## 1. Ordinary SU(2) star action at a center field

Use bit-coordinate vertices of the open unit four-cube, positive links, all 24 plaquettes. Embed the six center configurations from N32d by replacing the Z2 signs by ±I. For the pair i,j, every ij plaquette has trace -2 and every other plaquette has trace +2.

At a fixed vertex v multiply each outgoing link in direction a by a quaternion q_a in SU(2), keeping all other links fixed at their center values. For unavailable outgoing directions set q_a=1. Each positive link belongs to exactly three plaquettes, one for each other axis. If two outgoing links participate in one plaquette, they have a common base and the normalized trace is the original center sign times Re(q_a q_b^-1)=q_a·q_b. If only one is varied, its trace is the same expression with the other quaternion 1. This covers either orientation of the incident plaquette. Write epsilon_ab=-1 for the chosen pair, +1 otherwise. Thus the increase of the negative log Wilson density is exactly

    beta/2 * sum_(a<b) epsilon_ab |q_a-q_b|^2.                  (1)

Relabel the negative pair as 1,2 and the other axes as 3,4. A direct expansion shows

    sum_(a<b) epsilon_ab |q_a-q_b|^2
       = |q_1+q_2-q_3-q_4|^2 + 2|q_3-q_4|^2.                  (2)

In particular it is nonnegative for every choice of the varied SU(2) links, without a small-field expansion. Equality requires q_3=q_4 and q_1+q_2=2q_3. Since all are unit vectors in R^4, the equality case of the triangle inequality forces all four quaternions equal. At a non-root vertex at least one q_a is fixed to 1, hence the unique minimum is the unchanged configuration. At the all-zero vertex all directions are available and the common quaternion is precisely a local vertex gauge rotation. After this gauge freedom the minimum is unique.

The full-field configuration is nevertheless unstable against a joint variation of multiple stars. Rotate the four negative i-links with j-coordinate one together through a common Abelian angle theta from pi to zero. The spectator plaquettes stay at identity and the four ij plaquettes have normalized trace cos(theta). The action decreases along this path. Consequently coordinate-wise global minimization alone supplies no continuous communication barrier or spectral obstruction.

## 2. Degenerate quadratic form

In left exponential quaternion coordinates q_a=exp X_a at the minimum, the scalar-coordinate quadratic form has matrix

    L = [[1,1,-1,-1],
         [1,1,-1,-1],
         [-1,-1,3,-1],
         [-1,-1,-1,3]].

It has eigenvalues 0,0,4,4. The first zero direction is the common gauge variation at the root, and the second has X_1=-X_2, X_3=X_4=0. Along this second direction of angle theta the exact cost from (2) is 2 beta(1-cos(theta))^2, asymptotic to beta theta^4/2. There is no uniform positive quadratic Hessian for all boundary pins even on this fixed small cube.

At the root after quotienting by common multiplication there are six positive quadratic coordinates and three quartic coordinates. At any non-root vertex the quadratic matrix is the principal submatrix on the available outgoing directions and has no gauge zero mode. The non-gauge nullspace is three-dimensional for three available directions and for the exact pair {1,2} alone. Thus an all-boundary uniformly convex estimate fails on explicit compact configurations. It is consistent with estimates restricted to a good-curvature chart.

## 3. Root normalized conditional partition

Define A(beta) as the root conditional partition divided by the maximum unnormalized conditional density. Equivalently, it is the Haar integral of exp(-cost) with the relative cost in (1). Invariance under simultaneous quaternion multiplication allows fixing q_3=1 and integrating the other three independent Haar quaternions. The unique relative minimum and the exact form (2) give a degenerate Laplace expansion. Write q_1=exp(y+x), q_2=exp(y-x), q_4=exp z. With x=beta^-1/4 X, y=beta^-1/2 Y, z=beta^-1/2 Z, the exponent tends to

    (|X|^4 + |2Y-Z|^2 + 2|Z|^2)/2.

The real part in the first norm gives -|x|^2 to leading order. The vector cubic term odd in x cancels between q_1 and q_2. The Jacobian of (x,y)->(X_1,X_2) is eight and each of the three Haar log densities tends to 1/(2 pi^2). The volume scales as beta^(-15/4).

For an exact independent one-dimensional radial description of each pair, let a=|q_1+q_2| and b=|q_3+q_4|. Both have density

    p(t) = (2/pi) t^2 sqrt(1-t^2/4),  0<=t<=2.

This follows from the relative Haar quaternion dot-product density (2/pi)sqrt(1-u^2), with u=t^2/2-1. The pair directions are independent and uniform on the sphere in R^4, so the angular average of exp(beta a b cos phi) is 2 I_1(beta a b)/(beta a b), continued to one at zero. Equation (2) yields the exact two-dimensional integral

    A(beta) = integral_0^2 integral_0^2 p(a)p(b)
       exp[-4 beta - beta a^2/2 + beta b^2/2]
       [2 I_1(beta a b)/(beta a b)] da db.                      (3)

For large beta its exponent after extracting the Bessel exponential is beta[b^2-4-(a-b)^2/2], maximized only at a=b=2. With a=2-X/sqrt(beta), b=2-Y/beta, the limiting exponential is exp(-X^2/2-4Y). The radial Jacobian factors are beta^-3/4 and beta^-3/2, and the angular asymptotic contributes beta^-3/2. For rigor, split into a,b>=1 (where the classical integral representation gives uniform bound C exp(t)/(1+t)^(3/2) for 2 I_1(t)/t) and its complement (the extracted exponent is uniformly strictly negative there). In the near corner write X=sqrt(beta)(2-a), Y=beta(2-b). The scaled densities are bounded by C sqrt(X), C sqrt(Y), and for b>=1 one has beta(4-b^2)>=3Y. Also (X-Y/sqrt(beta))^2/2 >= X^2/4-Y^2/(2 beta) and Y<=beta, leaving an integrable majorant C sqrt(XY)e^(-X^2/4-5Y/2). Dominated convergence and the gamma integrals then prove

    beta^(15/4) A(beta) -> 2^(-3/4) Gamma(3/4) / pi^2.          (4)

The local log expansion gives the same constant. In particular a purely Gaussian quotient approximation at this pinned star would have an incorrect power of beta.

## 4. Numerical tensor follow-up

For the exact small star, (3) gives a positive scalar integral control for a future CUDA quadrature and independent CPU directed integration. Separately, N32b/N32r positive replicated factors permit a true SU(2) conditional variance contraction on the open one-cube, with all Haar representation/monomial integrals and explicit reciprocal tail. One should compare good pins versus the exact center-flux bad pins, keeping the latter's small probability and possible collective instability explicit. No calculation in this note has been used to infer a full SU(2) heat-bath gap or a continuum mass gap. The specific formula and source priority need independent review.

## Literature context

Center-valued stationary configurations and their signed Wilson quadratic fluctuation action have classical antecedents. J. Greensite, *The Confinement Problem in Lattice Gauge Theory*, arXiv:hep-lat/0301023, Section 5.1.1, Eqs. (97)–(104), reviews the center-background expansion and credits Bachas and Dashen. C. P. Bachas and R. F. Dashen, *Phase transitions and local minima of the action*, Nuclear Physics B 210 (1982) 583–597, doi:10.1016/0550-3213(82)90181-X, discusses nontrivial action minima and lattice phase transitions. M. Faber, J. Greensite and S. Olejnik, arXiv:hep-lat/0005017, concerns stability for a strong-coupling coarse effective SU(2) action in three dimensions. The present calculation is a different, fixed open four-cube outgoing-link conditional action, with an exact quartic root partition. Priority of that particular conditional formula has not been established.
