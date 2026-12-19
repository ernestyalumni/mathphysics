# YM-N32b — Positive reciprocal conditional-variance contractions

## Result and scope

For a finite compact-group lattice Gibbs law with nonnegative plaquette weights at most one, there is a monotone tensor expansion of each conditional block Dirichlet form using finitely many replicas and a positive first-rejection insertion. It gives upper and lower matrix bounds on a specified finite trial space. The remaining control for a physical-volume application is the conditional partition tail and completeness of the trial space.

## 1. Exact conditional form

Split a lattice configuration into block variables x and the fixed exterior z, with probability Haar measures on both. Write the unnormalized density as

    R(z) W(x,z),  0 < W(x,z) <= 1,
    W(x,z) = product over affected plaquettes p of w_p(x,z),
    A(z) = integral W(x,z) dx,
    Z = integral R(z) A(z) dz.

For Wilson SU(2) use w_p=exp(beta*(Re Tr(U_p)/2 - 1)), so each weight is in [exp(-2 beta),1]. All unaffected weights belong to R. The exact exterior marginal is R(z) A(z) dz / Z. For any bounded real f, the block energy is

    D(f) = E Var(f | z)
         = (1 / (2Z)) integral R(z) W(x,z) W(y,z)
              (f(x,z)-f(y,z))^2 / A(z) dx dy dz.                 (1)

The two block copies share the exterior and are independently resampled. A finite tensor contraction of the unnormalized two-copy numerator would miss the reciprocal A(z).

## 2. Monotone expansion

For integer m>=0 set

    R_m(A) = sum_{j=0}^m (1-A)^j.

Then A R_m(A)=1-(1-A)^(m+1). Replace 1/A in (1) by R_m(A) and call the resulting quadratic form D_m(f). Every summand is nonnegative and

    0 <= D_m(f) <= D_(m+1)(f) <= D(f),
    D(f)-D_m(f) = E_z[(1-A(z))^(m+1) Var(f|z)].                 (2)

The j-th term is an integral over two accepted block copies and j independent additional block copies with the same exterior, each additional copy carrying 1-W. To preserve pointwise positivity in a tensor representation, order the affected plaquettes p1,...,pk and use the exact identity

    1-product_i w_i = sum_i (1-w_i) product_{h<i} w_h.

A single two-state auxiliary index can record whether the first rejected plaquette has occurred. The weight in each network term is nonnegative on group configurations. Character expansion or other numerical contraction of these terms still needs its own directed truncation and rounding control.

For a fixed block and coupling the uniform lower A>=exp(-2 beta k) gives literal convergence, generally with a very large degree. An averaged bound can avoid the worst case. If O bounds osc_x f for all z and eta in (0,1), then

    0 <= D(f)-D_m(f)
        <= O^2/4 [Pr_ext(A<eta) + (1-eta)^(m+1)].               (3)

The exterior probability is always in the actual law. Another exact upper bound for the bracket's replacement E_ext[(1-A)^(m+1)] is

    (integral R dz / Z) * (m+1)^(m+1)/(m+2)^(m+2),

by maximizing u(1-u)^(m+1) on [0,1]. Its prefactor is a partition ratio, so it must be estimated for the same geometry. For a growing physical block its magnitude is an unresolved input.

## 3. Matrix-valued Ritz test

For bounded trial features f_1,...,f_r, use the polarization of (1) and (2). Let C be their global centered covariance matrix, G_m the summed D_m matrices over the chosen updates, and G the exact summed Dirichlet matrix. If B_v(z) dominates the squared Euclidean norm of the feature difference across the v block, then

    0 <= G-G_m <= sum_v E_z[(1-A_v)^(m+1) B_v(z)]/2 * I.

This follows directly from the two-copy form and Cauchy–Schwarz, with a harmless factor 1/2. One may use the sharper scalar variance bound per direction from (3). Restrict to the positive support of C and conjugate by C^(-1/2). Finite directed matrix inequalities bracket the generalized Rayleigh eigenvalues of the chosen span. Its minimal eigenvalue is an upper bound on the full invariant block heat-bath gap. To establish a lower bound on the full gap, an additional complementary-space estimate or a proven complete basis is essential.

## 4. Next bounded numerical packet

At the registered N32 open Z2 unit four-cube, the exterior class has cardinality c. With rational weight r=1/q use unnormalized orbit weight q^(F-d). The local conditional partition A is the class sum divided by c q^F after factoring out the unaffected faces. The unaffected-face factor is constant within that class and must be divided out. One may instead include all faces in W and set R=1, then A_class=sum_class q^(F-d)/(c q^F); this is an exact slower positive representation with the same conditional law. The latter will be used for the first arithmetic control.

For r=1 the m=0 form is exact. For any r and class positive weight, the sequence m=0,1,2,4,8,16 is monotone from below for each face and total face observable, and its defect equals the weighted exact conditional variance times (1-A_class)^(m+1). The directed numerical or exact rational reducer must verify (2) and (3) for every registered dimension/coupling, including the overall variance normalization. This requires the already frozen independent reader of N32 or a new independent exact reader before the program relies on the arithmetic. The SU(2) next step is an open one-cube trial-feature calculation using all incident intertwiners and positive replicated plaquette factors, followed by a bound on the exterior A-tail. The ordinary Wilson thermal transfer and this auxiliary heat-bath operator are different operators with distinct units.
